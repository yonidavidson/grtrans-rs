"""Regenerate HARMPI camera fixtures using the original and patched GRTRANS executables."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from camera_fixture import ROOT, write_camera

sys.path.insert(0, str(ROOT / "tests/python"))
from test_harmpi import CASES, options, write_harmpi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("patched", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "reference/fixtures/fortran")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, small, heated, bl3, mode, gmin, frames in CASES:
            for i in range(39, 43) if frames > 1 else [40]:
                write_harmpi(work, i, small, heated, bl3)
            opts = options(mode, gmin, frames)
            # Pressure-independent single-frame tests can run on the original
            # unless a full BL3 dump needs its uninitialized radius corrected.
            native = frames == 1 and (small or not bl3) and (gmin < 0 or mode == "RHO")
            exe = args.original if native else args.patched
            write_camera(exe, work, opts, args.out / f"harmpi_{name}.txt")


if __name__ == "__main__":
    main()
