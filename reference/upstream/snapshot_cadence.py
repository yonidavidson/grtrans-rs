"""Compare fractional snapshot cadence using four patched upstream executables."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from camera_fixture import ROOT, write_camera

sys.path.insert(0, str(ROOT / "tests/python"))
from test_snapshot_cadence import cadence_camera


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    models = ("harmpi", "iharm", "mb09", "thickdisk")
    for model in models:
        parser.add_argument(model, type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "reference/fixtures/fortran")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for model in models:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            opts = cadence_camera(work, model.upper())
            write_camera(getattr(args, model), work, opts, args.out / f"cadence_{model}.txt")


if __name__ == "__main__":
    main()
