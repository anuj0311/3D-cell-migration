# 3D cell migration

This Python workflow reconstructs T-cell trajectories in collagen from time-lapse fluorescence microscopy. It segments cells in each 3D image stack, links detections across frames and exports measured cell positions in micrometers. The 488 nm and 561 nm channels are processed independently.

[Installation](#installation) · [Example dataset](#example-dataset) · [Input data](#input-data-format) · [Output files](#output-files) · [Analysis workflow](#analysis-workflow) · [Parameters](#configuration-parameters)

## Installation

The workflow was tested with Python 3.12. The Bash commands below create a virtual environment and install the versions listed in [`requirements.txt`](requirements.txt).

```bash
git clone https://github.com/anuj0311/3D-cell-migration.git
cd 3D-cell-migration
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Example dataset

[`DonorC_crop.zip`](example/DonorC_crop.zip) contains a cropped field of view from Donor C. Each channel contains four time points (frames 8–11), with 38 optical sections per time point. Each section is a 256 × 256 pixel, 16-bit TIFF image.

Run the complete analysis from the repository root. The script reads the ZIP archive directly.

```bash
python scripts/run.py
```

The default settings produce the following results. Each detection contributes one row. Track counts include IDs observed in a single frame.

| Channel | Detections | Unique track IDs | Reference output |
| --- | ---: | ---: | --- |
| 488 nm | 11 | 4 | [tracks_488nm.csv](example/tracks_488nm.csv) |
| 561 nm | 15 | 4 | [tracks_561nm.csv](example/tracks_561nm.csv) |

The reference files contain algorithm-generated trajectories. The following commands check reproducibility on this crop. Both commands finish silently when the files match.

```bash
cmp results/tracks_488nm.csv example/tracks_488nm.csv
cmp results/tracks_561nm.csv example/tracks_561nm.csv
```

## Input data format

Each run processes one field of view. The input directory or ZIP archive must contain `C01/` (488 nm) and `C00/` (561 nm) at its root. Each TIFF file contains one 2D grayscale plane.

```text
FOV01/
├── C01/
│   ├── T0008_Z000.tif
│   ├── T0008_Z001.tif
│   └── ...
└── C00/
    ├── T0008_Z000.tif
    ├── T0008_Z001.tif
    └── ...
```

- `T` identifies the acquisition frame. Preserve the original frame numbers so that gaps are measured correctly.
- `Z` identifies the optical section. Within each channel, every frame must have the same number of consecutive planes starting at zero. All planes in a stack must have matching dimensions.
- The default settings require at least 27 samples along each axis, including 27 Z planes. The [marker spacing](#marker-spacing-and-stack-depth) determines this minimum.

Set `xy_um` and `z_um` in [`config.json`](config.json) to the acquisition pixel size and Z spacing. The following command writes the results for `FOV01` to a separate directory.

```bash
python scripts/run.py FOV01 --out results/FOV01
```

## Output files

[`write_tracks()`](scripts/image_io.py#L44-L48) writes `tracks_488nm.csv` and `tracks_561nm.csv` to the directory specified by `--out` (default `results/`). Reusing an output directory overwrites these files.

| Column | Definition |
| --- | --- |
| `frame` | Frame number from the TIFF filename. |
| `track_id` | Trajectory identifier within one field and channel. Each channel starts numbering independently at 1. |
| `label` | Segmented object identifier within one frame and channel. |
| `x_um`, `y_um`, `z_um` | Measured centroid in µm relative to the first voxel of the input stack. |
| `volume_vox` | Number of voxels in the segmented object. |

Rows are sorted by track ID and frame. The tracker records only observed positions and leaves gaps in the frame sequence. Computing migration speed requires the time interval between acquired frames.

## Analysis workflow

[`scripts/run.py`](scripts/run.py#L17-L32) runs the following steps for each channel.

| Stage | Method | Implementation |
| --- | --- | --- |
| Image loading | Group TIFF planes by frame and assemble each stack in Z, Y, X order. | [`read_channel()`](scripts/image_io.py#L35-L41), [`stacks()`](scripts/image_io.py#L16-L32) |
| Preprocessing | Remove background with a top-hat filter in each XY plane and apply 3D Gaussian smoothing. | [`preprocess()`](scripts/segmentation.py#L20-L36) |
| Segmentation | Detect peaks at multiple Laplacian of Gaussian (LoG) scales and use them as seeds for 3D watershed segmentation. | [`detect()`](scripts/segmentation.py#L39-L81) |
| Motion prediction | Estimate the next position with a constant-velocity Kalman filter. Restrict candidate detections by distance from the prediction and by prediction uncertainty. | [`predict()`](scripts/tracking.py#L28-L34) |
| Assignment | Score each candidate against the last observed cell. Solve a one-to-one assignment and retain links below the cost cutoff. | [`cost()`](scripts/tracking.py#L10-L25), [`track()`](scripts/tracking.py#L46-L100) |
| Track update | Correct the motion estimate for each accepted link. Start a new track for each unmatched detection. | [`update()`](scripts/tracking.py#L37-L43), [`track()`](scripts/tracking.py#L78-L100) |

## Configuration parameters

[`config.json`](config.json) contains 19 shared settings and four settings with separate defaults for each channel. [`run.py`](scripts/run.py#L23-L30) loads the file at the start of each run. Values in `488nm` or `561nm` override the corresponding `shared` values for that channel.

### Spatial calibration and preprocessing

| Parameter | Default | Definition |
| --- | --- | --- |
| `xy_um` | 0.5555555555555556 | Pixel size in both X and Y, in µm per pixel. |
| `z_um` | 12.0 | Distance between adjacent optical sections in µm. |
| `tophat_disk_radius` | 30 | Radius in pixels of the background removal filter in each XY plane. |
| `gauss_sigma_zyx` | `[0.8, 1.0, 1.0]` | Gaussian smoothing standard deviations in Z planes, Y pixels and X pixels, respectively. |

### Segmentation thresholds

| Parameter | Default | Definition |
| --- | --- | --- |
| `min_marker_distance_um` | 7.0 | Nominal minimum spacing between watershed seeds in µm, converted to an index distance as described below. |
| `log_weak_pctl` | 99.0 | LoG response percentile for the foreground mask. |
| `int_high_pctl` | 95.0 | Intensity percentile for the foreground mask. Voxels must exceed both foreground thresholds. |
| `log_strong_pctl` | 99.8 | LoG response percentile for seed selection. Higher values restrict seeds to stronger peaks. |
| `min_z_span` | 1 | Minimum depth of a segmented object's bounding box in Z planes. |

The [foreground and seed thresholds](scripts/segmentation.py#L51-L63) are calculated for each stack. The LoG percentiles use positive responses when more than 256 are available. Otherwise they use the full response volume.

#### Marker spacing and stack depth

[`detect()`](scripts/segmentation.py#L39-L63) computes `d = max(1, round(min_marker_distance_um / xy_um))` and applies the same index distance to Z, Y and X. With anisotropic voxels, the physical separation along Z differs from that in XY.

Peak detection excludes a border of `d` samples on each axis. Each dimension must therefore contain at least `2d + 1` samples. With the defaults, `d = 13`. In the 38-plane example, only Z indices 13–24 can contain watershed seeds. Segmented regions can extend beyond this range.

### Channel-specific parameters

| Parameter | 488 nm | 561 nm | Definition |
| --- | --- | --- | --- |
| `log_sigmas_xy` | `[3.3, 3.9, 5.6, 6.7]` | `[3.8, 4.4, 6.3, 7.6]` | LoG standard deviations in XY pixels. Larger values target broader features. |
| `min_cell_volume` | 153 | 249 | Minimum segmented volume in voxels. |
| `max_link_distance_um` | 50.0 | 30.0 | Search radius in µm around the predicted position for consecutive frames. |
| `gap_close_max_dist_um` | 60.0 | 40.0 | Search radius per elapsed frame interval in µm when linking across a gap. |

### Motion prediction and gap closing

| Parameter | Default | Definition |
| --- | --- | --- |
| `k_q` | 18.0 | Acceleration variance in µm²/frame⁴ used to scale Kalman process noise. Increasing it allows greater uncertainty in predicted motion. |
| `chi2_gate` | 13.8 | Maximum squared Mahalanobis distance from the predicted position. Smaller values reject more candidates. |
| `gap_close_max_frames` | 4 | Maximum difference between the current frame number and the last observed frame number. |

With the defaults, a track last seen at frame 8 can link to frame 12 across three missing observations. When `dt` exceeds one frame interval, the [search radius](scripts/tracking.py#L53-L70) is `dt × gap_close_max_dist_um`. Candidates must also pass the prediction and assignment thresholds.

### Assignment cost

Lower scores indicate closer matches. The [cost function](scripts/tracking.py#L10-L25) caps each component at 1 before multiplying it by its weight.

| Parameter | Default | Definition |
| --- | --- | --- |
| `w_dist` | 0.55 | Weight for centroid displacement from the last observation divided by the search radius. |
| `w_iou` | 0.30 | Weight for one minus the intersection over union of the two 3D bounding boxes. |
| `w_vol` | 0.10 | Weight for the change in segmented volume. |
| `w_app` | 0.05 | Weight for the change in the normalized 16-bin intensity histogram. |
| `tau_vol` | 0.7 | Divisor for the absolute log ratio of segmented volumes, using the natural logarithm. |
| `tau_app` | 0.8 | Divisor for the chi-square distance between intensity histograms. |
| `link_cost_cutoff` | 0.66 | An assigned pair is retained only when its total cost is strictly below this value. |

The four weights sum to 1 by default. The script uses them directly without rescaling. Increasing `tau_vol` or `tau_app` makes the corresponding penalty less sensitive to small differences.
