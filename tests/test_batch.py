from hashlib import md5
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import pandas as pd

from sporagent.batch import plan_tissues
from sporagent.objects import BUCKET, ObjectStore, PublishedObject
from sporagent.pairing import check_pair


class PlanningTests(TestCase):
    def test_deduplicates_tissue_modality_and_does_not_pair_same_patient_via_id_prefix(self):
        with TemporaryDirectory() as root:
            path = Path(root) / "tissues.parquet"
            rows = [
                ("cohort_p_0000", "imc", "exact"), ("cohort_p_0000", "imc", "exact"),
                ("cohort_p_0000", "he", "exact"), ("cohort_p_0001", "imc", "no alignment"),
                ("cohort_p_0002", "he", "no alignment"),
            ]
            frame = pd.DataFrame(rows, columns=["tissue_id", "modality", "alignment"])
            frame["dataset"] = "cohort"
            frame.to_parquet(path)
            plan = plan_tissues({"dataset":"cohort"}, path, technology="IMC")
            self.assertEqual(len(plan), 2)
            self.assertTrue(plan[0]["publisher_pair"])
            self.assertIsNone(plan[1]["he_alignment"])
            self.assertEqual(plan_tissues({"dataset":"cohort"}, path, paired_only=True), plan[:1])


class PairTests(TestCase):
    def test_requires_exact_publisher_pair_and_matching_physical_coordinates(self):
        spatial = {"calibrated":True,"shape_yx":[640,480],"scale_yx_um":[1.,1.],"origin_yx_um":[0.,0.]}
        self.assertEqual(check_pair(spatial,spatial,"exact","exact")[0], "registered")
        self.assertEqual(check_pair(spatial,spatial,"exact","no alignment")[0], "unregistered")
        self.assertEqual(check_pair(spatial,{**spatial,"origin_yx_um":[8.,0.]},"exact","exact")[0], "grid_mismatch")
        self.assertEqual(check_pair(spatial,{**spatial,"calibrated":False},"exact","exact")[0], "grid_unverified")


class FakeResponse(BytesIO):
    def __init__(self, content, url, etag):
        super().__init__(content)
        self.url = url
        self.headers = {"ETag":etag}

    def geturl(self):
        return self.url


class DownloadTests(TestCase):
    def test_caches_only_complete_objects_and_rechecks_sha(self):
        content = b"released SPORA fixture"
        calls = []

        class FixtureStore(ObjectStore):
            def fetch(self, url):
                calls.append(url)
                return FakeResponse(content, url, md5(content).hexdigest())

        with TemporaryDirectory() as directory:
            store = FixtureStore(directory)
            key = "spora-submissions/cohort/metadata/tissues.parquet"
            obj = PublishedObject(key, len(content), md5(content).hexdigest())
            path, evidence = store.obtain(obj)
            reused = store.obtain(obj)[1]
            self.assertEqual(reused, evidence)
            self.assertEqual(reused["url"], BUCKET + key)
            self.assertEqual(len(calls), 1)
            path.write_bytes(b"!" * len(content))
            self.assertEqual(store.obtain(obj)[0].read_bytes(), content)
            self.assertEqual(len(calls), 2)
            incomplete = PublishedObject(key + "-partial", len(content) + 1, "")
            with self.assertRaisesRegex(OSError, "length"):
                store.obtain(incomplete)
            self.assertFalse(store.path_for(incomplete.key).exists())
