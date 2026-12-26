"""Read 3D TIFF stacks and write one track table per channel."""

import csv
import re
import zipfile
from collections import defaultdict
from io import BytesIO

import numpy as np
import tifffile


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


def read_channel(source, name):
    """Stream a channel from a field directory or the bundled ZIP."""
    if source.is_file():
        with zipfile.ZipFile(source) as archive:
            yield from stacks(zipfile.Path(archive) / name)
    else:
        yield from stacks(source / name)


def write_tracks(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
