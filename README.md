# 3D cell migration

[`scripts/run.py`](scripts/run.py) tracks T cells in collagen separately in the 488 nm and 561 nm channels.

1. [`read_channel()`](scripts/image_io.py#L35-L41) reads one 3D TIFF stack per frame.
2. [`detect()`](scripts/segmentation.py#L39-L81) separates cells in each stack and measures their centers.
3. [`predict()`](scripts/tracking.py#L28-L34) uses a Kalman filter to estimate each cell’s next position.
4. [`cost()`](scripts/tracking.py#L10-L25) scores possible matches using distance, bounding-box overlap, volume and intensity.
5. [`track()`](scripts/tracking.py#L46-L100) links detections across frames and assigns each track an ID.

## Run the example

From the repository root, run with Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/run.py
```

[`write_tracks()`](scripts/image_io.py#L44-L48) saves one CSV per channel in `results/`. The [Donor C example](example/) includes the input stack and both expected CSVs.

## Use your own images

Set voxel spacing and thresholds in [config.json](config.json). The defaults require at least 27 Z planes. Place TIFFs named like `T0000_Z000.tif` in `FOV01/C01` (488 nm) and `FOV01/C00` (561 nm).

Run `python scripts/run.py FOV01 --out tracks` to export XYZ coordinates in µm.
