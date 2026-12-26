"""Segment and track cells independently in two fluorescence channels."""

import argparse
import json
from pathlib import Path

if __package__:
    from . import image_io, segmentation, tracking
else:
    import image_io, segmentation, tracking


ROOT = Path(__file__).resolve().parents[1]
CHANNELS = {"488nm": "C01", "561nm": "C00"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, help="Folder containing C01 and C00 TIFFs")
    parser.add_argument("--out", type=Path, default=Path("results"))
    args = parser.parse_args()

    source = args.folder or ROOT / "example/DonorC_crop.zip"
    config = json.loads((ROOT / "config.json").read_text())
    args.out.mkdir(parents=True, exist_ok=True)

    for channel, name in CHANNELS.items():
        settings = config["shared"] | config[channel]
        frames = image_io.read_channel(source, name)
        detections = ((frame, segmentation.detect(volume, settings)) for frame, volume in frames)
        rows = tracking.track(detections, settings)
        image_io.write_tracks(args.out / f"tracks_{channel}.csv", rows)


if __name__ == "__main__":
    main()
