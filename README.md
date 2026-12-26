# 3D cell migration

This Python pipeline uses time-lapse fluorescence microscopy images to reconstruct individual T-cell trajectories in 3D collagen matrices. It analyzes the 488 nm and 561 nm channels independently, segmenting cells in each 3D image stack and linking detections across time points. For each channel, the pipeline exports a CSV file with track IDs and cell centroid coordinates (X, Y, Z) in micrometers.

## Installation

The workflow was tested with Python 3.12. Package versions are listed in [`requirements.txt`](requirements.txt).

```bash
git clone https://github.com/anuj0311/3D-cell-migration.git
cd 3D-cell-migration
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Example dataset

Run the analysis from the repository root. The script reads [`DonorC_crop.zip`](example/DonorC_crop.zip) directly. This cropped field contains four time points with 38 Z planes per channel at each time point.

```bash
python scripts/run.py
```

The [`example/`](example/) directory includes the expected CSV files for comparison.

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

Preserve the original frame numbers (`T`) so the tracker measures gaps correctly. Within each channel, every frame must contain the same number of consecutive Z planes starting at zero. All planes in a stack must have matching dimensions.

Set `xy_um` and `z_um` in [`config.json`](config.json) to match the acquisition settings before processing a field.

```bash
python scripts/run.py FOV01 --out results/FOV01
```

## Output files

[`write_tracks()`](scripts/image_io.py#L44-L48) saves `tracks_488nm.csv` and `tracks_561nm.csv` in the directory specified by `--out` (default `results/`). Each row records one detection.

- `frame` and `label` identify the acquisition frame and segmented object within that frame.
- `track_id` links detections across frames within one field and channel.
- `x_um`, `y_um` and `z_um` give the measured centroid in µm relative to the first voxel of the stack.
- `volume_vox` gives the segmented volume in voxels.

## Analysis workflow

[`scripts/run.py`](scripts/run.py#L17-L32) runs the following steps for each channel.

1. [`read_channel()`](scripts/image_io.py#L35-L41) assembles TIFF planes into a 3D stack for each frame.
2. [`preprocess()`](scripts/segmentation.py#L20-L36) removes background and smooths the stack. [`detect()`](scripts/segmentation.py#L39-L81) uses multiscale Laplacian of Gaussian peaks to seed 3D watershed segmentation.
3. [`predict()`](scripts/tracking.py#L28-L34) uses a Kalman filter to estimate each cell’s next position.
4. [`cost()`](scripts/tracking.py#L10-L25) scores candidate matches using distance, bounding-box overlap, volume and intensity. [`track()`](scripts/tracking.py#L46-L100) assigns each detection to an existing or new track.

## Key parameters

[`config.json`](config.json) contains the complete settings. The `shared` section applies to both channels. The `488nm` and `561nm` sections specify channel-specific values.

| Parameter | 488 nm | 561 nm | Description |
| --- | ---: | ---: | --- |
| `xy_um` | 0.556 | 0.556 | XY pixel size in µm, rounded here to three decimals. |
| `z_um` | 12 | 12 | Spacing between Z planes in µm. |
| `min_marker_distance_um` | 7 | 7 | Nominal minimum spacing between watershed seeds in µm. |
| `log_strong_pctl` | 99.8 | 99.8 | Response percentile for selecting watershed seeds. |
| `min_cell_volume` | 153 | 249 | Minimum segmented volume in voxels. |
| `max_link_distance_um` | 50 | 30 | Search radius in µm around the predicted position in the next frame. |
| `gap_close_max_dist_um` | 60 | 40 | Search radius in µm per elapsed frame interval when linking across a gap. |
| `gap_close_max_frames` | 4 | 4 | Maximum frame difference for a link, allowing up to three missing observations. |
| `link_cost_cutoff` | 0.66 | 0.66 | Only assigned pairs with a lower cost are retained. |

**Stack depth** depends on [seed spacing](scripts/segmentation.py#L39-L63). The default settings require at least 27 samples along each axis. Seed detection excludes the first and last 13 Z planes, although segmented regions can extend into them.
