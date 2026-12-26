"""Segment and track cells independently in two fluorescence channels."""

import argparse
import csv
import json
import re
import zipfile
from collections import defaultdict
from io import BytesIO
from math import log
from pathlib import Path
from typing import NamedTuple

import cv2
import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from skimage import measure, morphology, segmentation
from skimage.feature import peak_local_max


ROOT = Path(__file__).resolve().parent
CHANNELS = {"488nm": "C01", "561nm": "C00"}
COLUMNS = ("frame", "track_id", "label", "x_um", "y_um", "z_um", "volume_vox")


def stacks(folder):
    """Read one Z stack at a time from a channel directory or its ZIP equivalent."""
    by_time = defaultdict(dict)
    for path in folder.iterdir():
        match = re.fullmatch(r"T(\d+)_Z(\d+)\.tiff?", path.name, re.IGNORECASE)
        if match:
            t, z = map(int, match.groups())
            if z in by_time[t]:
                raise ValueError(f"Duplicate plane {path}")
            by_time[t][z] = path
    if not by_time:
        raise ValueError(f"No T####_Z###.tif planes in {folder}")
    depth = len(next(iter(by_time.values())))
    for t, planes in sorted(by_time.items()):
        if depth < 2 or sorted(planes) != list(range(depth)):
            raise ValueError(f"Expected a complete zero-based Z stack at frame {t}")
        yield t, np.stack([tifffile.imread(BytesIO(planes[z].read_bytes())) for z in range(depth)])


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


def cost(a, b, radius, cfg):
    """Score the new detection against the last observed cell."""
    distance = np.linalg.norm(a.position - b.position)
    volume = abs(log(a.volume) - log(b.volume))
    h, k = a.histogram, b.histogram
    intensity = 0.5 * np.sum((h - k) ** 2 / (h + k + 1e-8))
    low = np.maximum(a.box[0], b.box[0])
    high = np.minimum(a.box[1], b.box[1])
    overlap = np.maximum(0, high - low).prod()
    union = (a.box[1] - a.box[0]).prod() + (b.box[1] - b.box[0]).prod() - overlap
    return (
        cfg["w_dist"] * min(distance / max(radius, 1e-6), 1)
        + cfg["w_vol"] * min(volume / cfg["tau_vol"], 1)
        + cfg["w_app"] * min(intensity / cfg["tau_app"], 1)
        + cfg["w_iou"] * (1 - np.clip(overlap / union, 0, 1))
    )


def predict(mean, covariance, dt, noise):
    """Advance the 3D position and velocity by dt frame intervals."""
    transition = np.eye(6)
    transition[:3, 3:] = dt * np.eye(3)
    acceleration = np.vstack([dt**2 / 2 * np.eye(3), dt * np.eye(3)])
    covariance = transition @ covariance @ transition.T + noise * (acceleration @ acceleration.T)
    return transition @ mean, covariance


def update(mean, covariance, position):
    """Correct a predicted Kalman state with a measured centroid."""
    innovation = covariance[:3, :3] + 16 * np.eye(3)
    gain = covariance[:, :3] @ np.linalg.solve(innovation, np.eye(3))
    mean = mean + gain @ (position - mean[:3])
    covariance = (np.eye(6) - gain @ np.eye(3, 6)) @ covariance
    return mean, covariance


def track(frames, cfg):
    """Track one channel across chronological (frame number, ZYX volume) pairs."""
    active, rows = {}, []
    next_id = 1
    for frame, volume in frames:
        cells = detect(volume, cfg)
        if not cells:
            continue
        active = {
            tid: state
            for tid, state in active.items()
            if frame - state[0] <= cfg["gap_close_max_frames"]
        }
        tree = cKDTree([cell.position for cell in cells])
        costs = np.full((len(active), len(cells)), 1e6)
        predictions = []
        for i, (tid, (last_frame, previous, mean, covariance)) in enumerate(active.items()):
            dt = frame - last_frame
            mean, covariance = predict(mean, covariance, dt, cfg["k_q"])
            predictions.append((tid, mean, covariance))
            radius = cfg["max_link_distance_um"] if dt == 1 else dt * cfg["gap_close_max_dist_um"]
            precision = np.linalg.inv(covariance[:3, :3] + 1e-6 * np.eye(3))
            for j in tree.query_ball_point(mean[:3], radius):
                delta = cells[j].position - mean[:3]
                if delta @ precision @ delta <= cfg["chi2_gate"]:
                    costs[i, j] = cost(previous, cells[j], radius, cfg)

        # Apply the cutoff after one-to-one assignment, then start new IDs.
        matched = {
            j: predictions[i]
            for i, j in zip(*linear_sum_assignment(costs))
            if costs[i, j] < cfg["link_cost_cutoff"]
        }
        for j, cell in enumerate(cells):
            if j in matched:
                tid, mean, covariance = matched[j]
                mean, covariance = update(mean, covariance, cell.position)
            else:
                tid = next_id
                next_id += 1
                mean = np.r_[cell.position, np.zeros(3)]
                covariance = 1000 * np.eye(6)
            active[tid] = (frame, cell, mean, covariance)
            z, y, x = cell.position
            rows.append(
                dict(
                    frame=frame,
                    track_id=tid,
                    label=cell.label,
                    x_um=x,
                    y_um=y,
                    z_um=z,
                    volume_vox=cell.volume,
                )
            )
    return sorted(rows, key=lambda row: (row["track_id"], row["frame"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, help="Folder containing C01 and C00 TIFFs")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()
    config = json.loads((ROOT / "config.json").read_text())
    args.out.mkdir(parents=True, exist_ok=True)
    for channel, name in CHANNELS.items():
        settings = config["shared"] | config[channel]
        if args.folder is not None:
            rows = track(stacks(args.folder / name), settings)
        else:
            with zipfile.ZipFile(ROOT / "example/DonorC_crop.zip") as archive:
                rows = track(stacks(zipfile.Path(archive) / name), settings)
        with (args.out / f"tracks_{channel}.csv").open("w", newline="") as file:
            writer = csv.DictWriter(file, COLUMNS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
