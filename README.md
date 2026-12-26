# 3D cell migration

The script tracks T cells in collagen separately in the 488 nm and 561 nm channels.

1. [`detect()`](track.py#L75-L117) separates cells in each 3D image stack and measures their centers.
2. [`predict()`](track.py#L138-L144) uses a Kalman filter to estimate each cell’s next position.
3. [`cost()`](track.py#L120-L135) scores possible matches using distance (55%), bounding-box overlap (30%), volume (10%) and intensity (5%).
4. [`track()`](track.py#L156-L211) links detections across frames and assigns each track an ID.

## Run the example

From the repository root, run with Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python track.py
```

The script writes one CSV per channel to `results/`. The [Donor C example](example/) includes the input stack and both expected CSVs.

## Use your own images

Set voxel spacing and thresholds in [config.json](config.json). The defaults require at least 27 Z planes. Place TIFFs named like `T0000_Z000.tif` in `FOV01/C01` (488 nm) and `FOV01/C00` (561 nm).

Run `python track.py FOV01 --out tracks` to export XYZ coordinates in µm.
