"""Regenerate HARMPI camera fixtures using the original and patched GRTRANS executables."""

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
from test_harmpi import CASES, options, write_harmpi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("patched", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "reference/fixtures/fortran")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    template = (ROOT / "reference/fixtures/harm/inputs.in").read_text()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "files.in").write_text(
            "&files\n ifile='inputs.in',ofile='out.fits',\n/\n"
        )
        for name, small, heated, bl3, mode, gmin, frames in CASES:
            for i in range(39, 43) if frames > 1 else [40]:
                write_harmpi(work, i, small, heated, bl3)
            opts = options(mode, gmin, frames)
            deck = template
            for key, value in {**opts, "cflag": 1}.items():
                if isinstance(value, str):
                    value = repr(value)
                if isinstance(value, list):
                    value = ",".join(map(str, value))
                deck, n = re.subn(rf"(?m)^ {key}=.*,$", f" {key}={value},", deck)
                if n != 1:
                    raise ValueError(f"expected one assignment for {key}")
            (work / "inputs.in").write_text(deck)
            (work / "out.fits").unlink(missing_ok=True)
            # Pressure-independent single-frame tests can run on the original
            # unless a full BL3 dump needs its uninitialized radius corrected.
            native = frames == 1 and (small or not bl3) and (gmin < 0 or mode == "RHO")
            exe = args.original if native else args.patched
            subprocess.run(
                [exe.resolve()],
                cwd=work,
                env={**os.environ, "OMP_NUM_THREADS": "1"},
                check=True,
            )
            with fits.open(work / "out.fits") as hdus:
                data = np.concatenate(
                    [h.data.reshape(16, opts["nvals"]) for h in hdus[1:]]
                )
            np.savetxt(args.out / f"harmpi_{name}.txt", data, fmt="%.9e")


if __name__ == "__main__":
    main()
