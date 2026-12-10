"""Download only exact, indexed objects from the public SPORA release."""

from dataclasses import dataclass
from hashlib import file_digest, sha256
from http.client import IncompleteRead
import json
from pathlib import Path, PurePosixPath
import re
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode, urlsplit
from urllib.request import Request, urlopen
from xml.etree import ElementTree


BUCKET = "https://livingobjects.ebi.ac.uk/bioimaging-01-pub/"
PREFIX = "spora-submissions/"
MIB = 1024**2


@dataclass(frozen=True)
class PublishedObject:
    key: str
    size: int
    etag: str

    @property
    def url(self):
        return BUCKET + quote(self.key, safe="/")


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temp = Path(stream.name)
        try:
            json.dump(value, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
        except BaseException:
            stream.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


class ObjectStore:
    def __init__(self, root, budget=None):
        self.root = Path(root).resolve()
        self.budget = budget
        self.downloaded = 0
        self.inventories = {}
        self.directories = {}

    def fetch(self, url):
        request = Request(url, headers={"User-Agent": "sporagent SPORA public object client",
                                        "Accept-Encoding": "identity"})
        return urlopen(request, timeout=45)

    def list(self, dataset, relative):
        prefix = self.prefix(dataset, relative)
        if prefix in self.inventories:
            return self.inventories[prefix]
        result = {}
        for page in self.pages(prefix):
            for item in page.findall("{*}Contents"):
                key, size, etag = (item.findtext("{*}" + field) for field in ("Key", "Size", "ETag"))
                if not key or not key.startswith(prefix) or not size or not size.isdecimal():
                    raise ValueError("Invalid record in the SPORA object list")
                if key.endswith("/") and int(size) == 0:
                    continue
                self.path_for(key)
                obj = PublishedObject(key, int(size), (etag or "").strip('"'))
                if key in result and result[key] != obj:
                    raise ValueError("Conflicting object versions in the SPORA inventory")
                result[key] = obj
        inventory = tuple(result.values())
        self.inventories[prefix] = inventory
        return inventory

    def folders(self, dataset, relative):
        prefix = self.prefix(dataset, relative)
        if prefix in self.directories:
            return self.directories[prefix]
        children = set()
        for page in self.pages(prefix, delimiter="/"):
            for item in page.findall("{*}CommonPrefixes"):
                key = item.findtext("{*}Prefix")
                if not key or not key.startswith(prefix) or not key.endswith("/"):
                    raise ValueError("Invalid directory record in the SPORA object list")
                self.path_for(key.rstrip("/"))
                child = key[len(prefix):-1]
                if child and "/" not in child:
                    children.add(child)
        folders = tuple(sorted(children))
        self.directories[prefix] = folders
        return folders

    def pages(self, prefix, **options):
        params = {"list-type": 2, "prefix": prefix, "max-keys": 1000, **options}
        seen_tokens = set()
        while True:
            url = BUCKET + "?" + urlencode(params)
            with self.fetch(url) as response:
                self.check_origin(response.geturl(), BUCKET)
                xml = response.read(2 * MIB + 1)
            if len(xml) > 2 * MIB:
                raise ValueError("SPORA object list is larger than the metadata limit")
            try:
                page = ElementTree.fromstring(xml)
            except ElementTree.ParseError as exc:
                raise ValueError("SPORA object list is not valid XML") from exc
            if not page.tag.endswith("ListBucketResult") or page.findtext("{*}Prefix") != prefix:
                raise ValueError("The object list did not identify the requested SPORA prefix")
            yield page
            if page.findtext("{*}IsTruncated") != "true":
                return
            token = page.findtext("{*}NextContinuationToken")
            if not token or token in seen_tokens:
                raise ValueError("Invalid pagination token from the SPORA object list")
            seen_tokens.add(token)
            params["continuation-token"] = token

    def exact(self, dataset, relative):
        key = self.prefix(dataset, relative)
        return next((obj for obj in self.list(dataset, relative) if obj.key == key), None)

    @staticmethod
    def prefix(dataset, relative):
        if not re.fullmatch(r"[a-z0-9_]+", dataset):
            raise ValueError("Invalid SPORA cohort name")
        if any(part in (".", "..") for part in relative.split("/")) or not re.fullmatch(r"[A-Za-z0-9_.\-/]*", relative):
            raise ValueError("Invalid SPORA object prefix")
        return PREFIX + dataset + "/" + relative.lstrip("/")

    @staticmethod
    def check_origin(actual, expected):
        parsed, reference = urlsplit(actual), urlsplit(expected)
        if ((parsed.scheme, parsed.netloc, parsed.path) != (reference.scheme, reference.netloc, reference.path)
                or parsed.username or parsed.password):
            raise ValueError("Unexpected redirect from the SPORA object store")

    def path_for(self, key):
        rel = key.removeprefix(PREFIX)
        parts = PurePosixPath(rel).parts
        if (not key.startswith(PREFIX) or rel.startswith("/") or not parts or ".." in parts
                or not all(re.fullmatch(r"[A-Za-z0-9_.-]+", part) for part in parts)):
            raise ValueError("Unsafe object path in the SPORA source")
        path = self.root.joinpath(*parts).resolve()
        if not path.is_relative_to(self.root):
            raise ValueError("SPORA object path leaves the download root")
        return path

    def obtain(self, obj):
        for attempt in range(3):
            try:
                return self.obtain_once(obj)
            except (URLError, TimeoutError, ConnectionError, IncompleteRead) as exc:
                if attempt == 2 or isinstance(exc, HTTPError) and exc.code not in {408, 429, 500, 502, 503, 504}:
                    raise
                time.sleep(attempt + 1)

    def obtain_once(self, obj):
        destination = self.path_for(obj.key)
        receipt = self.root / ".receipts" / (sha256(obj.key.encode()).hexdigest() + ".json")
        official = {"key":obj.key,"bytes":obj.size,"etag":obj.etag,"url":obj.url}
        if destination.is_file() and receipt.is_file():
            try:
                saved = json.loads(receipt.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                saved = {}
            if all(saved.get(field) == value for field,value in official.items()) and destination.stat().st_size == obj.size:
                with destination.open("rb") as stream:
                    if file_digest(stream, "sha256").hexdigest() == saved.get("sha256"):
                        return destination, saved

        if self.budget is not None and self.downloaded + obj.size > self.budget:
            raise OSError(f"Batch byte budget reached before {obj.key}")
        destination.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=destination.parent, delete=False) as stream:
            temporary = Path(stream.name)
            count, digest = 0, sha256()
            try:
                with self.fetch(obj.url) as response:
                    self.check_origin(response.geturl(), obj.url)
                    remote_etag = response.headers.get("ETag", "").strip('"')
                    if obj.etag and remote_etag and remote_etag != obj.etag:
                        raise OSError("SPORA changed the object version after listing")
                    while block := response.read(MIB):
                        count += len(block)
                        if count > obj.size:
                            raise OSError("SPORA object exceeds the listed size")
                        digest.update(block)
                        stream.write(block)
                if count != obj.size:
                    raise OSError("SPORA object length differs from the public inventory")
                stream.close()
                if re.fullmatch(r"[a-fA-F0-9]{32}", obj.etag):
                    with temporary.open("rb") as data:
                        if file_digest(data, "md5").hexdigest() != obj.etag.lower():
                            raise OSError("SPORA object failed its single-part ETag check")
                temporary.replace(destination)
                evidence = {**official, "sha256":digest.hexdigest()}
                write_json(receipt,evidence)
                return destination, evidence
            finally:
                self.downloaded += count
                stream.close()
                temporary.unlink(missing_ok=True)
