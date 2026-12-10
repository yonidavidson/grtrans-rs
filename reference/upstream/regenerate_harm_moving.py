"""Generate the three-frame HARM moving-velocity reference from patched c76cb11."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from camera_fixture import ROOT, write_camera

sys.path.insert(0, str(ROOT / "tests/python"))
from test_harm_moving import options, write_sequence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grtrans", type=Path)
    parser.add_argument(
        "--out", type=Path, default=ROOT / "reference/fixtures/fortran/harm_moving.txt"
    )
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_sequence(ROOT, work)
        write_camera(args.grtrans, work, options(), args.out)


if __name__ == "__main__":
    main()
