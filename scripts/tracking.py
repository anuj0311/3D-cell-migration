"""Link cell detections across frames in one fluorescence channel."""

from math import log

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree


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
    """Assign track IDs to chronological (frame number, detections) pairs."""
    active, rows = {}, []
    next_id = 1
    for frame, cells in frames:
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
