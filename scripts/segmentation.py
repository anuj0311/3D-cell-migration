"""Segment cells in a 3D stack and measure their positions and appearance."""

from typing import NamedTuple

import cv2
import numpy as np
from scipy import ndimage as ndi
from skimage import measure, morphology, segmentation
from skimage.feature import peak_local_max


class Detection(NamedTuple):
    label: int
    position: np.ndarray  # Z, Y, X in micrometers
    volume: float
    box: np.ndarray
    histogram: np.ndarray


def preprocess(volume, cfg):
    """Remove background in each plane, then smooth and normalize the volume."""
    image = volume.astype(np.float32, copy=False)
    lo, hi = np.percentile(image, (1, 99))
    if hi <= lo:
        lo, hi = float(image.min()), float(image.max()) + 1
    scale = 255 / (hi - lo)
    planes = np.clip(image * scale - lo * scale, 0, 255).astype(np.uint8)
    size = 2 * cfg["tophat_disk_radius"] + 1
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (size, size))
    filtered = np.empty_like(image)
    for z, plane in enumerate(planes):
        top = cv2.morphologyEx(plane, cv2.MORPH_TOPHAT, kernel)
        filtered[z] = (top.astype(np.float32) / 255) * (hi - lo)
    smooth = ndi.gaussian_filter(filtered, cfg["gauss_sigma_zyx"])
    lo, hi = np.percentile(smooth, (1, 99))
    return np.clip((smooth - lo) / (hi - lo), 0, 1) if hi > lo else np.zeros_like(smooth)


def detect(volume, cfg):
    """Seed a 3D watershed with multiscale Laplacian of Gaussian peaks."""
    spacing = max(1, round(cfg["min_marker_distance_um"] / cfg["xy_um"]))
    if volume.ndim != 3 or min(volume.shape) <= 2 * spacing:
        raise ValueError(f"Peak detection needs at least {2 * spacing + 1} samples along each Z, Y and X axis.")
    image = preprocess(volume, cfg)
    response = np.zeros_like(image)
    for s in cfg["log_sigmas_xy"]:
        sz = max(0.5, s * (cfg["xy_um"] / cfg["z_um"]) * 0.6)
        laplace = ndi.gaussian_laplace(image, sigma=(sz, s, s))
        np.maximum(response, -(s**2) * laplace, out=response)

    positive = response[response > 0]
    weak, strong = np.percentile(
        positive if positive.size > 256 else response, [cfg["log_weak_pctl"], cfg["log_strong_pctl"]]
    )
    mask = (response > weak) & (image > np.percentile(image, cfg["int_high_pctl"]))
    mask = morphology.binary_opening(mask, footprint=np.ones((1, 3, 3), bool))
    mask = morphology.remove_small_holes(mask, area_threshold=64)
    peaks = peak_local_max(
        ndi.maximum_filter(response, size=(3, 1, 1)),
        min_distance=spacing,
        labels=mask,
        threshold_abs=strong,
    )
    seeds = np.zeros_like(mask)
    seeds[tuple(peaks.T)] = True
    gradient = np.linalg.norm(np.gradient(image), axis=0)
    labels = segmentation.watershed(gradient, measure.label(seeds), mask=mask)

    scale = np.array([cfg["z_um"], cfg["xy_um"], cfg["xy_um"]])
    cells = []
    for region in measure.regionprops(labels):
        if region.area < cfg["min_cell_volume"] or region.bbox[3] - region.bbox[0] < cfg["min_z_span"]:
            continue
        position = (region.centroid * scale).astype(np.float32)
        box = np.reshape(region.bbox, (2, 3)) * scale
        values = image[region.slice][region.image]
        histogram = np.histogram(values, bins=16, range=(0, 1))[0].astype(np.float32)
        cells.append(
            Detection(region.label, position, float(region.area), box, histogram / histogram.sum())
        )
    return cells
