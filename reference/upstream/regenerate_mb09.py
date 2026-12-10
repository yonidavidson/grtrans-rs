"""Regenerate MB09 fixtures with two compiled GRTRANS binaries and the power driver."""

import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/python"))
from test_mb09 import write_mb09


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for binary in ("original", "series", "power"):
        parser.add_argument(binary, type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "reference/fixtures/fortran")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    template = (ROOT / "reference/fixtures/harm/inputs.in").read_text()
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for i in range(39, 44):
            write_mb09(work, i)
        (work / "files.in").write_text(
            "&files\n ifile='inputs.in',ofile='out.fits',\n/\n"
        )
        for mode, channels, frames in [
            ("RHO", 1, 1),
            ("POLSYNCHTH", 4, 1),
            ("POLSYNCHTH", 4, 3),
        ]:
            deck = template
            options = dict(
                fname="'MB09'",
                fdfile="'dump'",
                fgfile="'grid'",
                ename=repr(mode),
                nvals=channels,
                cflag=1,
                nn="4,4,90",
                nt=frames,
                fnt=2 if frames > 1 else 1,
                nload=1,
                dt=3,
                findf=40,
                i2=16,
                iname="'delo'",
                gmin=4,
                gridvals="6,12,-1,1",
                mumin=0.12,
                mumax=0.12,
                mdotmin=1e13,
                mdotmax=1e13,
            )
            for key, value in options.items():
                deck, count = re.subn(rf"(?m)^ {key}=.*,$", f" {key}={value},", deck)
                if count != 1:
                    raise ValueError(f"expected one assignment for {key}")
            (work / "inputs.in").write_text(deck)
            (work / "out.fits").unlink(missing_ok=True)
            executable = args.original if frames == 1 else args.series
            subprocess.run([executable.resolve()], cwd=work, env=env, check=True)
            with fits.open(work / "out.fits") as hdus:
                data = np.concatenate([h.data.reshape(16, channels) for h in hdus[1:]])
            np.savetxt(args.out / f"mb09_{mode.lower()}_{frames}.txt", data, fmt="%.9e")
        subprocess.run([args.power.resolve()], cwd=work, env=env, check=True)
        (args.out / "mb09_power.txt").write_bytes(
            (work / "mb09_power.txt").read_bytes()
        )


if __name__ == "__main__":
    main()
