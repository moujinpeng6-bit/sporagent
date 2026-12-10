"""Verify the publisher's paired-tissue claim against both released image grids."""

import math

import numpy as np
from PIL import Image, ImageDraw

from .matrix import image_grid


def check_pair(spatial, he, mx_alignment, he_alignment):
    if he is None:
        state = "unregistered" if mx_alignment == "no alignment" else "missing_he"
        return state, "No H&E image with this exact SPORA tissue ID was available at the selected resolution"
    if mx_alignment != "exact" or he_alignment != "exact":
        return "unregistered", "The release does not mark both modalities for this tissue as exactly aligned"
    if spatial["shape_yx"] != he["shape_yx"]:
        return "grid_mismatch", "Multiplex and H&E image sizes differ"
    if not spatial["calibrated"] or not he["calibrated"]:
        return "grid_unverified", "Both images need supported OME-Zarr scales, origins and micrometre units"
    for field in ("scale_yx_um", "origin_yx_um"):
        if not np.allclose(spatial[field], he[field], rtol=1e-6, atol=1e-6):
            return "grid_mismatch", "Multiplex and H&E physical pixel scales or origins differ"
    return "registered", "Publisher marks both images exact; same tissue ID, size, physical scale and origin verified"


def grayscale(image, stride):
    channel = np.asarray(image[0, ::stride, ::stride], dtype=float)
    if not np.isfinite(channel).all():
        raise ValueError("Non-finite intensity in multiplex preview")
    low, high = np.percentile(channel, (1, 99.5))
    scaled = (channel - low) * (255 / (high - low)) if high > low else np.zeros(channel.shape)
    return np.clip(scaled, 0, 255).astype(np.uint8)


def outlines(mask, stride):
    thumbnail = mask[::stride, ::stride]
    edge = np.zeros(thumbnail.shape, dtype=bool)
    edge[1:, :] |= thumbnail[1:, :] != thumbnail[:-1, :]
    edge[:, 1:] |= thumbnail[:, 1:] != thumbnail[:, :-1]
    return edge & (thumbnail != 0)


def overlay(mx_path, he_path, mask, mpp, output):
    multiplex, grid = image_grid(mx_path, mpp)
    stride = max(1, math.ceil(max(grid["shape_yx"]) / 900))
    reference = grayscale(multiplex, stride)
    mx = np.repeat(reference[:, :, None], 3, axis=2)
    panels = [("Multiplex channel 1", mx)]
    if he_path is not None:
        he, _ = image_grid(he_path, mpp)
        if he.shape[0] != 3:
            raise ValueError("Expected a three-channel H&E image")
        rgb = np.moveaxis(he[:, ::stride, ::stride], 0, -1)
        if not np.isfinite(rgb).all():
            raise ValueError("Non-finite intensity in H&E preview")
        rgb = np.clip(rgb, 0, 255).astype(np.uint8)
        panels.append(("H&E", rgb))
        combined = rgb.copy()
    else:
        combined = mx.copy()
    if mask is not None:
        combined[outlines(mask, stride)] = (0, 209, 240)
        panels.append(("H&E + cell boundaries" if he_path else "Multiplex + cell boundaries", combined))
    elif he_path is not None:
        combined[:, :, 1] = np.maximum(combined[:, :, 1], reference)
        combined[:, :, 2] = np.maximum(combined[:, :, 2], reference)
        panels.append(("H&E + multiplex signal (cyan)", combined))
    width, height = reference.shape[1], reference.shape[0]
    sheet = Image.new("RGB", (len(panels) * (width + 8) + 8, height + 32), "#161920")
    draw = ImageDraw.Draw(sheet)
    for index, (title, pixels) in enumerate(panels):
        x = 8 + index * (width + 8)
        draw.text((x, 6), title, fill="white")
        sheet.paste(Image.fromarray(pixels), (x, 25))
    sheet.save(output)
