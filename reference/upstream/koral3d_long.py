"""Generate density and polarized camera frames from the 38-column KORAL3D reader."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"
sys.path.insert(0, str(HERE.parents[1] / "tests/python"))
from test_koral import repack_cells, write_snapshot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grtrans", required=True, type=Path)
    parser.add_argument("--output", type=Path, default=FIXTURES / "fortran/koral3d_long.txt")
    parser.add_argument("--packed", action="store_true", help="pack and wrap the cells in all four dumps")
    args = parser.parse_args()
    deck = (FIXTURES / "harm/inputs.in").read_text()
    changes = [("150,150,400", "4,4,90"), ("i2=22500", "i2=16"),
               ("-13,13,-13,13", "6,12,-1,1"), ("0.6428", "0.12"),
               ("fname='HARM'", "fname='KORAL3D'"), ("fhfile='dump040'", "fhfile='header'"),
               ("iname='lsoda'", "iname='delo'"), (" nt=1,", " nt=3,"), (" fnt=1,", " fnt=2,"),
               (" dt=5.0,", " dt=20,"), (" ftscl=1.0,", " ftscl=1.5,"),
               (" fscalefac=1.0,", " fscalefac=2.0,")]
    for before, after in changes:
        assert before in deck, before
        deck = deck.replace(before, after)
    outputs = []
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        for index in range(39, 43):
            write_snapshot(directory, index, False, volume=True, long_format=True)
            if args.packed:
                repack_cells(directory / f"dump{index:04}", 1)
        shutil.copyfile(FIXTURES / "harm/files.in", directory / "files.in")
        for mode, count, gmin in [("RHO", 1, -1), ("POLSYNCHTH", 4, -1), ("POLSYNCHTH", 4, 4)]:
            inputs = deck.replace("ename='POLSYNCHTH'", f"ename='{mode}'").replace(
                " nvals=1,", f" nvals={count},").replace(" gmin=1.0,", f" gmin={gmin},")
            (directory / "inputs.in").write_text(inputs)
            (directory / "grtrans.out").unlink(missing_ok=True)
            subprocess.run([args.grtrans.resolve()], cwd=directory, check=True, stdout=subprocess.DEVNULL,
                           env={**os.environ, "OMP_NUM_THREADS": "1"})
            with fits.open(directory / "grtrans.out") as hdus:
                assert len(hdus) == 4
                outputs.append(np.vstack([h.data.reshape(16, count) for h in hdus[1:]]))
    np.savetxt(args.output, np.column_stack(outputs), fmt="%.17g")


if __name__ == "__main__":
    main()
