"""Build an AnnData protein intensity matrix from an SPORA image and cell mask."""

from hashlib import file_digest
import json
import math
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

import anndata as ad
import numpy as np
import pandas as pd
import zarr

from . import __version__


MULTIPLEX = {"imc", "codex", "cycif", "mibi", "if", "orion"}
BLOCK = 512


def resolution_name(mpp):
    if not math.isfinite(mpp) or mpp <= 0:
        raise ValueError("Pixel size must be a positive number in micrometres per pixel")
    value = np.format_float_positional(mpp, trim="0")
    if "." not in value:
        value += ".0"
    return value.replace(".", "_") + "mpp"


def channel_metadata(root, modality, tissue_id):
    channel_path = root / modality / "channels.parquet"
    available_path = root / modality / "channels_per_tissue.parquet"
    channels = pd.read_parquet(channel_path)
    names = channels["channel_name"]
    if not names.map(lambda value: isinstance(value, str) and bool(value.strip())).all() or not names.is_unique:
        raise ValueError("Channel names must be nonempty and unique")
    if not available_path.exists():
        return channels.set_index("channel_name", drop=False), [channel_path], "whole_panel_inferred_from_image_shape"

    availability = pd.read_parquet(available_path)
    if "tissue_id" in availability.columns:
        availability = availability.set_index("tissue_id")
    if not availability.index.is_unique or list(availability.columns) != names.tolist():
        raise ValueError("The availability table must follow the channel panel and have unique tissue IDs")
    if tissue_id not in availability.index:
        raise ValueError("The requested tissue is absent from the channel availability table")
    measured = availability.loc[tissue_id].to_numpy()
    if not all(isinstance(value, (bool, np.bool_)) for value in measured):
        raise ValueError("Channel availability flags must be explicit booleans")
    return channels.loc[measured.astype(bool)].set_index("channel_name", drop=False), [channel_path, available_path], "explicit"


def image_grid(path, mpp):
    group = zarr.open_group(path, mode="r")
    attrs = group.attrs.asdict()
    multiscales = attrs.get("ome", attrs).get("multiscales", [])
    if len(multiscales) != 1:
        raise ValueError("Expected one OME-Zarr image pyramid")
    metadata = multiscales[0]
    axes = [axis["name"] if isinstance(axis, dict) else axis for axis in metadata["axes"]]
    if axes != ["c", "y", "x"]:
        raise ValueError(f"Expected SPORA image axes (c, y, x); found {axes}")
    level = metadata["datasets"][0]
    base = level["path"]
    if not re.fullmatch(r"[A-Za-z0-9_-]+", base):
        raise ValueError("Unexpected path for the highest-resolution image level")
    image = group[base]
    if image.ndim != 3 or image.dtype.kind not in "iuf":
        raise ValueError("The selected image must be a numeric channel-by-height-by-width array")
    operations = [*level.get("coordinateTransformations", []), *metadata.get("coordinateTransformations", [])]
    pixel_scale, origin = np.ones(2), np.zeros(2)
    calibrated = any(item["type"] == "scale" for item in operations) and all(
        isinstance(axis, dict) and axis.get("unit") in {"micrometer", "micrometre"} for axis in metadata["axes"][1:])
    supported = True
    for item in operations:
        kind = item["type"]
        if kind not in {"scale", "translation"}:
            supported = False
            continue
        vector = np.asarray(item[kind], dtype=float)
        if vector.shape != (3,) or not np.isfinite(vector).all() or (kind == "scale" and np.any(vector <= 0)):
            raise ValueError("Invalid coordinate transform in the OME-Zarr metadata")
        if kind == "scale":
            pixel_scale *= vector[1:]
            origin *= vector[1:]
        else:
            origin += vector[1:]
    if calibrated and supported and not np.allclose(pixel_scale, mpp, rtol=1e-6, atol=0):
        raise ValueError("The OME-Zarr pixel size differs from the requested SPORA grid")
    return image, {"level":base,"shape_yx":list(image.shape[1:]),"axes":axes,"scale_yx_um":pixel_scale.tolist(),
                   "origin_yx_um":origin.tolist(),"calibrated":calibrated and supported}


def open_image(path, mpp):
    image, grid = image_grid(path, mpp)
    return image, grid["level"]


def instance_mask(root, resolution, tissue_id, mask_set):
    directory = root / "segmentations" / resolution / "cell_masks"
    filename = tissue_id + ".npz"
    if mask_set is not None:
        if not re.fullmatch(r"instances(?:_[a-z0-9_]+)?", mask_set):
            raise ValueError("Choose an instance mask set such as instances or instances_virtues")
        return directory / mask_set / filename
    default = directory / "instances" / filename
    if default.is_file():
        return default
    choices = sorted(path for path in directory.glob("instances_*/" + filename) if path.is_file())
    if len(choices) != 1:
        available = ", ".join(path.parent.name for path in choices)
        message = f"Multiple instance masks exist; use --mask-set ({available})" if choices else "No instance mask found for the requested tissue and resolution"
        raise ValueError(message)
    return choices[0]


def cell_means(image, mask):
    ids = np.unique(mask)
    if len(ids) and ids[-1] > np.iinfo(np.int64).max:
        raise ValueError("The cell mask label is outside the supported integer range")
    ids = ids[ids != 0].astype(np.int64)
    if not len(ids):
        raise ValueError("The selected segmentation contains no cells")
    counts = np.zeros(len(ids), dtype=np.int64)
    positions = np.zeros((len(ids), 2), dtype=np.float64)
    sums = np.zeros((len(ids), image.shape[0]), dtype=np.float64)

    for top in range(0, mask.shape[0], BLOCK):
        for left in range(0, mask.shape[1], BLOCK):
            region = slice(top, top + BLOCK), slice(left, left + BLOCK)
            labels = mask[region]
            yy, xx = np.nonzero(labels)
            if not len(yy):
                continue
            active, inverse = np.unique(labels[yy, xx], return_inverse=True)
            rows = np.searchsorted(ids, active)
            counts[rows] += np.bincount(inverse)
            positions[rows, 0] += np.bincount(inverse, weights=xx + left + 0.5)
            positions[rows, 1] += np.bincount(inverse, weights=yy + top + 0.5)
            for channel in range(image.shape[0]):
                values = image[(channel, *region)][yy, xx]
                if not np.isfinite(values).all():
                    raise ValueError(f"Non-finite image intensities in channel {channel}")
                sums[rows, channel] += np.bincount(inverse, weights=values)
    return ids, counts, positions / counts[:, None], sums / counts[:, None]


def source_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write_matrix(data, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=output.parent, suffix=".h5ad", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        data.write_h5ad(temporary, compression="gzip")
        # Publish only a finished file, without replacing another run's output.
        lock = output.with_name(output.name + ".lock")
        with lock.open("x", encoding="utf-8"):
            pass
        try:
            if output.exists():
                raise FileExistsError(f"Output already exists: {output}")
            if os.name == "nt":
                temporary.rename(output)
            else:
                temporary.replace(output)
        finally:
            lock.unlink(missing_ok=True)
    finally:
        temporary.unlink(missing_ok=True)


def build_matrix(root, tissue_id, modality, mpp, output, *, cofactor=None, catalog_record=None, mask_set=None,
                 pairing_evidence=None):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", tissue_id) or modality not in MULTIPLEX:
        raise ValueError("Provide a tissue ID and a supported SPORA multiplex modality")
    if cofactor is not None and (not math.isfinite(cofactor) or cofactor <= 0):
        raise ValueError("The arcsinh cofactor must be finite and greater than zero")
    if output.suffix != ".h5ad" or output.exists():
        raise ValueError("Choose a new .h5ad output path")

    resolution = resolution_name(mpp)
    tissue_path = root / "metadata" / "tissues.parquet"
    tissues = pd.read_parquet(tissue_path)
    tissue_rows = tissues[tissues["tissue_id"].eq(tissue_id)]
    selected = tissue_rows.loc[tissue_rows["modality"].eq(modality), ["dataset", "tissue_id", "modality"]].drop_duplicates()
    if len(selected) != 1 or pd.isna(selected.iloc[0]["dataset"]) or selected.iloc[0]["dataset"] != root.name:
        raise ValueError("The dataset, tissue and modality do not uniquely match the tissue manifest")
    if catalog_record and catalog_record["dataset"] != root.name:
        raise ValueError("The local dataset does not match the selected SPORA catalog record")

    marker_info, channel_inputs, channel_scope = channel_metadata(root, modality, tissue_id)
    mask_path = instance_mask(root, resolution, tissue_id, mask_set)
    image_path = root / modality / resolution / "images" / f"{tissue_id}.ome.zarr"
    if not mask_path.is_file() or not image_path.is_dir():
        raise ValueError("The selected tissue needs both the instance mask and the multiplex image at this resolution")
    image, image_level = open_image(image_path, mpp)
    with np.load(mask_path, allow_pickle=False) as source:
        mask = source["mask"]
    if mask.ndim != 2 or mask.dtype.kind not in "iu" or np.any(mask < 0):
        raise ValueError("A cell instance mask must be a 2D array of nonnegative integer labels")
    if image.shape != (len(marker_info), *mask.shape) or not len(marker_info):
        raise ValueError("Image shape does not match the measured channel panel and instance mask")

    ids, pixel_counts, xy, raw = cell_means(image, mask)
    obs = pd.DataFrame({"cell_id": ids, "tissue_id": tissue_id, "segmented_pixels": pixel_counts},
                       index=pd.Index([f"{tissue_id}:{i}" for i in ids], name="observation_id"))
    # Preserve missing channel annotations with H5AD-compatible categoricals.
    marker_info.index = pd.Index(marker_info.index.to_numpy(dtype=object), name="marker")
    for name in marker_info.select_dtypes(include="string"):
        marker_info[name] = pd.Categorical(marker_info[name].to_numpy(dtype=object, na_value=None))
    data = ad.AnnData(X=raw, obs=obs, var=marker_info)
    data.obsm["image_xy"] = xy
    data.obsm["spatial"] = xy * mpp
    data.uns["spatial_reference"] = {"unit": "micrometre", "axes": ["x", "y"], "pixel_size_um": mpp,
                                     "origin": "top-left of selected image grid", "image_level": image_level}
    inputs = [tissue_path, *channel_inputs, mask_path]
    image_metadata = image_path / "zarr.json"
    if image_metadata.is_file():
        inputs.append(image_metadata)
    source = {"dataset":root.name,"tissue_id":tissue_id,"modality":modality,"raw_matrix":"mean stored image intensity per cell mask label",
              "mask_set":mask_path.parent.name,
              "channel_availability": channel_scope,"image":image_path.relative_to(root).as_posix(),
              "file_sha256":{path.relative_to(root).as_posix():source_hash(path) for path in inputs},"builder_version":__version__}
    if catalog_record:
        source["catalog_record"] = catalog_record
    if pairing_evidence is not None:
        data.uns["pairing_evidence_json"] = json.dumps(pairing_evidence, ensure_ascii=False)
    data.uns["source_record_json"] = json.dumps(source, ensure_ascii=False)

    if cofactor is not None:
        data.layers["arcsinh"] = np.arcsinh(raw / cofactor)
        data.uns["normalization"] = {"layer":"arcsinh", "formula":"arcsinh(mean_intensity / cofactor)", "cofactor":cofactor}
    write_matrix(data, output)
    return {"output":str(output),"cells":data.n_obs,"markers":data.n_vars,"sha256":source_hash(output)}
