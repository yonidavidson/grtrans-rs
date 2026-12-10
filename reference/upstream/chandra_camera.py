"""Regenerate the two BBPOL atmosphere-table images with the pinned executable."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grtrans", required=True, type=Path)
    parser.add_argument("--output", type=Path, default=FIXTURES / "fortran/chandra_camera.txt")
    args = parser.parse_args()
    deck = (FIXTURES / "thindisk/inputs.in").read_text()
    for before, after in [("100,100,1", "3,3,1"), ("i2=10000", "i2=9"), ("nfreq=25", "nfreq=2"),
                          ("fmax=6.31e+18", "fmax=4.82e+16"), ("-21,21,-21,21", "6,14,6,14")]:
        deck = deck.replace(before, after)
    records = []
    for label in ["ascending", "descending"]:
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "inputs.in").write_text(deck)
            shutil.copyfile(FIXTURES / "thindisk/files.in", work / "files.in")
            shutil.copyfile(HERE / f"chandra_{label}.dat", work / "ch24_vals.txt")
            subprocess.run([args.grtrans.resolve()], cwd=work, check=True, stdout=subprocess.DEVNULL,
                           env={**os.environ, "OMP_NUM_THREADS": "1"})
            with fits.open(work / "grtrans.out") as hdus:
                assert len(hdus) == 3
                records.extend(np.stack([h.data.reshape(9, 4) for h in hdus[1:]]).reshape(18, 4))
    np.savetxt(args.output, records, fmt="%.17g")


if __name__ == "__main__":
    main()
