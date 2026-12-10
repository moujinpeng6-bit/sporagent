import html
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from sporagent.catalog import parse_catalog, search


class CatalogTests(TestCase):
    def test_filters_published_catalog_fields_and_preserves_accession(self):
        entry = {
            "accession_id":"BIA-SPORA-001", "name":"example", "paperTitle":"Breast cancer imaging",
            "modalities":["IMC"], "cancer":["Breast"], "type":"ROI", "patients":1,"images":1,"hasHE":False,
            "publicationUrl":"https://doi.org/10.0000/test", "globus_link":"https://example.org/materials",
        }
        payload = html.escape(json.dumps([entry, entry]), quote=True)
        source = f'<section data-datasets="{payload}"></section>'.encode()
        result = parse_catalog(source)
        self.assertEqual(len(result), 1)
        self.assertEqual(search(result, "breast", "imc", "ROI")[0]["accession"], "BIA-SPORA-001")
        self.assertEqual(search(result, with_he=True), [])


class MatrixTests(TestCase):
    def test_extracts_only_measured_channels_and_keeps_raw_intensities(self):
        import anndata as ad
        import numpy as np
        import pandas as pd
        import zarr

        from sporagent.matrix import build_matrix

        with TemporaryDirectory() as directory:
            root = Path(directory) / "example"
            tissue = "example_patient_0000"
            metadata = root / "metadata"
            metadata.mkdir(parents=True)
            pd.DataFrame({"dataset":[root.name], "tissue_id":[tissue], "modality":["imc"]}).to_parquet(
                metadata / "tissues.parquet")
            modality = root / "imc"
            image_dir = modality / "1_0mpp" / "images"
            image_dir.mkdir(parents=True)
            pd.DataFrame({"channel_name":["CD3", "CD8", "CD20"]}).to_parquet(modality / "channels.parquet")
            pd.DataFrame({"CD3":[True], "CD8":[False], "CD20":[True]}, index=[tissue]).to_parquet(
                modality / "channels_per_tissue.parquet")
            group = zarr.open_group(image_dir / f"{tissue}.ome.zarr", mode="w")
            group.attrs["ome"] = {"multiscales":[{"axes":[{"name":axis} for axis in "cyx"],
                                                  "datasets":[{"path":"s0"}]}]}
            group.create_array("s0", data=np.array([[[1, 3, 8], [99, 2, 4]], [[2, 4, 6], [100, 8, 10]]], dtype=np.float32))
            masks = root / "segmentations" / "1_0mpp" / "cell_masks" / "instances"
            masks.mkdir(parents=True)
            np.savez_compressed(masks / f"{tissue}.npz", mask=np.array([[1, 1, 19], [0, 0, 19]], dtype=np.uint16))
            output = root / "matrix.h5ad"
            build_matrix(root, tissue, "imc", 1.0, output, cofactor=5)
            matrix = ad.read_h5ad(output)
            self.assertEqual(matrix.var_names.tolist(), ["CD3", "CD20"])
            self.assertEqual(matrix.obs["cell_id"].tolist(), [1, 19])
            np.testing.assert_allclose(matrix.X, [[2, 3], [6, 8]])
            np.testing.assert_allclose(matrix.layers["arcsinh"], np.arcsinh(matrix.X / 5))
            np.testing.assert_allclose(matrix.obsm["spatial"], [[1, 0.5], [2.5, 1]])
            with self.assertRaisesRegex(ValueError, "new .h5ad"):
                build_matrix(root, tissue, "imc", 1.0, output)
