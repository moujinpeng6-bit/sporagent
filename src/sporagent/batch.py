"""Discover, fetch, verify and build one provenance-aware result per SPORA tissue."""

from contextlib import contextmanager
import csv
from hashlib import sha256
from html import escape
import json
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from urllib.parse import quote

import numpy as np
import pandas as pd

from . import __version__
from .matrix import MULTIPLEX, build_matrix, image_grid, resolution_name, source_hash
from .objects import MIB, ObjectStore, write_json
from .pairing import check_pair, overlay


@contextmanager
def output_lock(root):
    root.mkdir(parents=True, exist_ok=True)
    with (root / ".batch.lock").open("a+b") as handle:
        try:
            if os.name == "nt":
                import msvcrt
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise OSError(f"Another SPORA batch is already writing to {root}") from exc
        yield


def plan_tissues(record, path, tissues=(), technology=None, paired_only=False):
    frame = pd.read_parquet(path, columns=["dataset", "tissue_id", "modality", "alignment"])
    if frame["dataset"].isna().any() or not frame["dataset"].eq(record["dataset"]).all():
        raise ValueError("Tissue manifest dataset differs from the official cohort")
    if frame["tissue_id"].isna().any() or frame["modality"].isna().any():
        raise ValueError("Missing tissue or modality in the SPORA manifest")
    frame = frame.drop(columns="dataset").drop_duplicates()
    modalities = {technology.casefold()} if technology else MULTIPLEX
    if modalities & {"if", "cycif"}:
        modalities = modalities | {"if", "cycif"}
    result = []
    for key, group in frame.groupby("tissue_id", sort=True):
        if not isinstance(key, str) or not key or not all(c.isascii() and (c.isalnum() or c in "_-") for c in key):
            raise ValueError("Unsafe or missing SPORA tissue ID")
        if tissues and key not in tissues:
            continue
        aligns = {}
        for modality, rows in group.groupby("modality"):
            values = {"" if pd.isna(a) else str(a).strip().casefold() for a in rows["alignment"]}
            aligns[modality] = next(iter(values)) if len(values) == 1 else "conflicting metadata"
        for modality in sorted(modalities & MULTIPLEX & aligns.keys()):
            he_alignment = aligns.get("he")
            matched = aligns[modality] == he_alignment == "exact"
            if not paired_only or matched:
                result.append({"tissue_id":key,"modality":modality,"mx_alignment":aligns[modality],
                               "he_alignment":he_alignment,"publisher_pair":matched})
    return result


def required(store, dataset, rel):
    obj = store.exact(dataset, rel)
    if obj is None:
        raise FileNotFoundError(f"SPORA inventory does not list {rel}")
    return store.obtain(obj)


def fetch_image(store, dataset, tissue, modality, resolution):
    relative = f"{modality}/{resolution}/images/{tissue}.ome.zarr/"
    metadata, header = required(store, dataset, relative + "zarr.json")
    attrs = json.loads(metadata.read_text(encoding="utf-8"))["attributes"]
    multiscales = attrs.get("ome", attrs)["multiscales"]
    if len(multiscales) != 1:
        raise ValueError("Expected one SPORA image pyramid")
    level = multiscales[0]["datasets"][0]["path"]
    if not isinstance(level, str) or not level or not all(c.isascii() and (c.isalnum() or c in "_-") for c in level):
        raise ValueError("Unexpected path for the released image resolution")
    objects = store.list(dataset, relative + level + "/")
    key_prefix = store.prefix(dataset, relative + level + "/")
    if len(objects) < 2 or not any(obj.key == key_prefix + "zarr.json" for obj in objects):
        raise FileNotFoundError(f"The SPORA inventory has no complete image level under {relative}")
    returned = [store.obtain(obj) for obj in objects]
    listed = {path for path,_ in returned}
    actual = {path.resolve() for path in (metadata.parent / level).rglob("*") if path.is_file()}
    if actual != listed:
        raise ValueError("The cached image level differs from the current SPORA object inventory")
    return metadata.parent, [header, *(evidence for _,evidence in returned)]


def find_mask(store, dataset, tissue, resolution, mask_set):
    prefix = f"segmentations/{resolution}/cell_masks/"
    filename = tissue + ".npz"
    if mask_set:
        return required(store, dataset, f"{prefix}{mask_set}/{filename}")
    original = store.exact(dataset, f"{prefix}instances/{filename}")
    if original:
        return store.obtain(original)
    options = [store.exact(dataset, f"{prefix}{name}/{filename}")
               for name in store.folders(dataset, prefix) if name.startswith("instances_")]
    options = [obj for obj in options if obj]
    if len(options) != 1:
        problem = "Multiple instance masks were published; select --mask-set" if options else "No cell instance mask is published at this resolution"
        raise FileNotFoundError(problem)
    return store.obtain(options[0])


def fetch_mask(store, dataset, tissue, resolution, mask_set, shape):
    path, receipt = find_mask(store, dataset, tissue, resolution, mask_set)
    with np.load(path, allow_pickle=False) as archive:
        mask = archive["mask"]
    if (mask.shape != tuple(shape) or mask.dtype.kind not in "iu" or np.any(mask < 0)
            or not np.any(mask > 0)):
        raise ValueError("Cell labels must be positive integers in the multiplex image grid")
    return mask, path.parent.name, receipt


def nonempty_he_image(path, mpp):
    image, grid = image_grid(path, mpp)
    if image.shape[0] != 3:
        raise ValueError("The H&E image does not have three RGB channels")
    stride = max(1, math.ceil(max(grid["shape_yx"]) / 500))
    preview = np.asarray(image[:, ::stride, ::stride])
    if not np.isfinite(preview).all() or float(np.ptp(preview)) <= 0:
        raise ValueError("The H&E preview has no usable image intensities")
    return grid


def one_tissue(store, record, plan, source, out, mpp, cofactor, mask_set, tissues_receipt):
    dataset, tissue, modality = record["dataset"], plan["tissue_id"], plan["modality"]
    resolution = resolution_name(mpp)
    assets = [tissues_receipt]
    reasons = {}
    mask, chosen_mask_set, he_path, he_grid = None, None, None, None
    mx_path, got = fetch_image(store, dataset, tissue, modality, resolution)
    assets.extend(got)
    _, mx_grid = image_grid(mx_path, mpp)
    if plan["he_alignment"] is not None:
        try:
            he_path, got = fetch_image(store, dataset, tissue, "he", resolution)
            assets.extend(got)
            he_grid = nonempty_he_image(he_path, mpp)
        except (OSError, ValueError, KeyError, RuntimeError) as exc:
            reasons["he"] = str(exc)
    pair, pair_reason = check_pair(mx_grid, he_grid, plan["mx_alignment"], plan["he_alignment"])
    if pair != "registered":
        reasons.setdefault("he", pair_reason)
    pair_evidence = {"status":pair,"reason":pair_reason,"tissue_id":tissue,
                     "publisher_alignment":{"multiplex":plan["mx_alignment"],"he":plan["he_alignment"]},
                     "multiplex_grid":mx_grid,"he_grid":he_grid}

    try:
        _, got = required(store,dataset,f"{modality}/channels.parquet")
        assets.append(got)
        channel_options = store.exact(dataset,f"{modality}/channels_per_tissue.parquet")
        if channel_options:
            _, got = store.obtain(channel_options)
            assets.append(got)
        elif (store.root / dataset / modality / "channels_per_tissue.parquet").exists():
            raise ValueError("Cached channel availability table is absent from the current release")
    except (OSError, ValueError) as exc:
        reasons["channels"] = str(exc)
    try:
        mask, chosen_mask_set, got = fetch_mask(store,dataset,tissue,resolution,mask_set,mx_grid["shape_yx"])
        assets.append(got)
    except (OSError, ValueError, KeyError) as exc:
        reasons["mask"] = str(exc)

    labels = (["2"] if pair == "registered" else ["2?"] if plan["he_alignment"] is not None or
              plan["mx_alignment"] in {"exact", "no alignment"} else [])
    identity = {"catalog_record":record,"tissue_id":tissue,"modality":modality,"mpp":mpp,"cofactor":cofactor,
                "pair":pair_evidence,"assets":[(a["key"],a["sha256"]) for a in sorted(assets,key=lambda a:a["key"])],
                "version":__version__}
    digest = sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    base = out / "artifacts" / digest[:20]
    folder = base
    attempt = 0
    while folder.exists():
        manifest = folder / "record.json"
        if manifest.is_file():
            existing = json.loads(manifest.read_text(encoding="utf-8"))
            if existing["fingerprint"] != digest:
                raise ValueError("Conflicting artifact identity")
            valid_outputs = all((out / item["path"]).is_file() and source_hash(out / item["path"]) == item["sha256"]
                                for item in existing["outputs"].values())
            if valid_outputs and not ({"matrix", "overlay"} & existing["reasons"].keys()):
                return existing
        attempt += 1
        folder = base.with_name(f"{base.name}-r{attempt}")

    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as staging:
        stage = Path(staging) / "result"
        stage.mkdir()
        outputs = {}
        counts = None
        if mask is not None and "channels" not in reasons:
            try:
                catalog_record = {**record,"catalog_evidence":source}
                counts = build_matrix(store.root / dataset,tissue,modality,mpp,stage / "matrix.h5ad",cofactor=cofactor,
                                      catalog_record=catalog_record,mask_set=chosen_mask_set,pairing_evidence=pair_evidence)
                outputs["matrix"] = {"path":(folder / "matrix.h5ad").relative_to(out).as_posix(),"sha256":counts["sha256"]}
            except (OSError, ValueError, KeyError, RuntimeError) as exc:
                reasons["matrix"] = str(exc)
        labels.append("3" if counts else "3?")
        if counts or pair == "registered":
            try:
                destination = stage / "overlay.png"
                overlay(mx_path,he_path if pair == "registered" else None,mask if counts else None,mpp,destination)
                outputs["overlay"] = {"path":(folder / destination.name).relative_to(out).as_posix(),"sha256":source_hash(destination)}
            except (OSError, ValueError, KeyError, RuntimeError) as exc:
                reasons["overlay"] = str(exc)
        row = {"accession":record["accession"],"dataset":dataset,**plan,"image_extent":record["image_extent"],
               "tissue_or_disease":record["tissue_or_disease"],"labels":labels,"resolution":"cell" if counts else "unverified",
               "cells":counts["cells"] if counts else None,"markers":counts["markers"] if counts else None,
               "pairing":pair_evidence,"reasons":reasons,"outputs":outputs,"asset_receipts":assets,
               "fingerprint":digest,"cofactor":cofactor}
        write_json(stage / "record.json",row)
        stage.rename(folder)
    return row


def write_reports(out, result):
    write_json(out / "batch.json", result)
    columns = ("accession", "dataset", "tissue_id", "modality", "image_extent", "labels", "cells", "markers", "pairing", "overlay", "matrix", "reasons")
    with (out / "slices.csv").open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        for row in result["slices"]:
            values = {name:row.get(name) for name in columns}
            values.update(labels=" ".join(row.get("labels", [])),pairing=row.get("pairing", {}).get("status", "unverified"),
                          overlay=row.get("outputs", {}).get("overlay", {}).get("path", ""),
                          matrix=row.get("outputs", {}).get("matrix", {}).get("path", ""),
                          reasons=" | ".join(row.get("reasons", {}).values()))
            writer.writerow(values)
    pages = []
    for row in result["slices"]:
        preview = row.get("outputs", {}).get("overlay", {}).get("path")
        matrix = row.get("outputs", {}).get("matrix", {}).get("path")
        files = f'<a href="{quote(matrix)}">Download H5AD</a>' if matrix else ""
        image = f'<a href="{quote(preview)}"><img loading="lazy" src="{quote(preview)}" alt="Slice overlay"></a>' if preview else ""
        reasons = " ".join(escape(reason) for reason in row.get("reasons", {}).values())
        tags = " ".join(f"<code>{escape(tag)}</code>" for tag in row.get("labels", []))
        tissue = escape(", ".join(row.get("tissue_or_disease", [])))
        proof = escape(row.get("pairing", {}).get("reason", ""))
        measures = f'{row["cells"]:,} cells × {row["markers"]} markers' if row.get("cells") else ""
        pages.append(f'<article><h2>{escape(row["tissue_id"])}</h2><p>{escape(row["accession"])} · '
                     f'{escape(row["modality"])} · {escape(row["image_extent"])} · {tissue} {tags}</p>'
                     f'<p>{proof}</p><p>{reasons}</p><p>{measures} {files}</p>{image}</article>')
    if result["project_errors"]:
        pages.insert(0, "<ul>" + "".join(f'<li>{escape(key)} · {escape(reason)}</li>'
                                        for key,reason in result["project_errors"].items()) + "</ul>")
    (out / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>SPORA slice audit</title><style>body{margin:2rem auto;padding:0 1rem;max-width:70rem;font-family:system-ui;'
        'color:#1c2330;background:#f5f7fa}article{background:white;padding:1rem;margin:1rem 0;border-radius:.7rem}'
        'h2{overflow-wrap:anywhere;font-size:1.1rem}img{display:block;width:min(100%,50rem);margin-top:1rem}a{color:#164782}'
        'input{font:inherit;padding:.45rem}code{background:#e8edf6;border-radius:.25rem;padding:.15rem .3rem}</style>'
        f'<h1>SPORA slice audit</h1><p>{len(result["slices"])} slices · <a href="batch.json">Evidence JSON</a>'
        ' · <a href="slices.csv">Slice CSV</a></p><label>Filter slices <input id="filter" type="search"></label>'
        + "".join(pages) + '<script>const field=document.querySelector("#filter");field.addEventListener("input",()=>{'
        'const text=field.value.toLowerCase().trim();for(const row of document.querySelectorAll("article"))'
        '{row.hidden=!row.textContent.toLowerCase().includes(text);}});</script></html>',encoding="utf-8")


def run_batch(records, source, out, *, mpp, cofactor, tissues=(), technology=None, paired_only=False,
              limit=None, plan_only=False, max_download_mib=None, mask_set=None):
    resolution_name(mpp)
    if not math.isfinite(cofactor) or cofactor <= 0:
        raise ValueError("The arcsinh cofactor must be finite and positive")
    if ((limit is not None and limit < 1)
            or (max_download_mib is not None and (not math.isfinite(max_download_mib) or max_download_mib <= 0))):
        raise ValueError("Batch limits must be positive")
    if mask_set and not re.fullmatch(r"instances(?:_[a-z0-9_]+)?", mask_set):
        raise ValueError("Invalid instance mask set")
    out = out.resolve()
    store = ObjectStore(out / "downloads", int(max_download_mib*MIB) if max_download_mib is not None else None)
    result = {"source":source,"plan_only":plan_only,"slices":[],"project_errors":{}}
    preserve = set()
    with output_lock(out):
        for record in records:
            dataset = record["dataset"]
            print(f"Checking cohort {dataset}", file=sys.stderr, flush=True)
            try:
                path, evidence = required(store,dataset,"metadata/tissues.parquet")
                planned = plan_tissues(record,path,tissues,technology,paired_only)
            except (OSError, ValueError, KeyError, RuntimeError) as exc:
                result["project_errors"][dataset] = str(exc)
                continue
            for plan in planned:
                if limit is not None and len(result["slices"]) >= limit:
                    break
                key = (record["accession"],plan["tissue_id"],plan["modality"],mpp)
                if key in preserve:
                    continue
                preserve.add(key)
                row = {**plan,"accession":record["accession"],"dataset":dataset,"image_extent":record["image_extent"],
                       "tissue_or_disease":record["tissue_or_disease"],"labels":[]}
                if not plan_only:
                    try:
                        row = one_tissue(store,record,plan,source,out,mpp,cofactor,mask_set,evidence)
                    except (OSError, ValueError, KeyError, RuntimeError) as exc:
                        row.update(labels=["2?","3?"] if plan["publisher_pair"] else ["3?"], reasons={"slice":str(exc)})
                    print(f'{plan["tissue_id"]} {plan["modality"]} {" ".join(row["labels"])}',
                          file=sys.stderr, flush=True)
                result["slices"].append(row)
            if limit is not None and len(result["slices"]) >= limit:
                break
        if tissues:
            found = {row["tissue_id"] for row in result["slices"]}
            result["unselected_tissue_ids"] = sorted(set(tissues) - found)
        result["downloaded_bytes"] = store.downloaded
        if plan_only:
            write_json(out / "plan.json", result)
        else:
            write_reports(out,result)
    return result
