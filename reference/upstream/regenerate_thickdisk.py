"""Regenerate THICKDISK camera and analysis fixtures from patched c76cb11."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from camera_fixture import ROOT, write_camera

sys.path.insert(0, str(ROOT / "tests/python"))
from test_thickdisk import CASES, options, write_thickdisk


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grtrans", type=Path)
    parser.add_argument("profiles", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "reference/fixtures/fortran")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for i in range(39, 44):
            write_thickdisk(work, i)
        for name, grid, mode, jonfix, frames in CASES:
            write_camera(
                args.grtrans,
                work,
                options(grid, mode, jonfix, frames),
                args.out / f"thickdisk_{name}.txt",
            )
        subprocess.run(
            [args.profiles.resolve()],
            cwd=work,
            env={**os.environ, "OMP_NUM_THREADS": "1"},
            check=True,
        )
        for criterion in (0, 1):
            name = f"thickdisk_profiles_{criterion}.txt"
            lines = (work / name).read_text().splitlines()
            (args.out / name).write_text(
                "".join(line.rstrip() + "\n" for line in lines)
            )


if __name__ == "__main__":
    main()
