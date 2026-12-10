"""Generate the three-frame HARM moving-velocity reference from patched c76cb11."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from camera_fixture import ROOT, write_camera

sys.path.insert(0, str(ROOT / "tests/python"))
from test_harm_moving import options, pack_sequence, write_sequence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grtrans", type=Path)
    parser.add_argument(
        "--out", type=Path, default=ROOT / "reference/fixtures/fortran/harm_moving.txt"
    )
    parser.add_argument("--packed", action="store_true", help="use a separate grid header and wrapped polar columns")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_sequence(ROOT, work)
        opts = options()
        if args.packed:
            pack_sequence(work)
            opts["fhfile"] = "grid.head"
        write_camera(args.grtrans, work, opts, args.out)


if __name__ == "__main__":
    main()
