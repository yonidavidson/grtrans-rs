"""Regenerate the 35-column formatted HARM3D images with the pinned executable."""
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
from test_harm3d import write_snapshot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grtrans", required=True, type=Path)
    parser.add_argument("--series", action="store_true", help="compare a rolling two-snapshot window")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    deck = (FIXTURES / "harm/inputs.in").read_text()
    for before, after in [("150,150,400", "4,4,90"), ("i2=22500", "i2=16"),
                          ("-13,13,-13,13", "4,14,4,14"), ("fname='HARM'", "fname='HARM3D'"),
                          ("fhfile='dump040'", "fhfile='header'"), ("iname='lsoda'", "iname='delo'")]:
        assert before in deck
        deck = deck.replace(before, after)
    frames = 3 if args.series else 1
    if args.series:
        for before, after in [(" nt=1,", " nt=3,"), (" fnt=1,", " fnt=2,"),
                              (" dt=5.0,", " dt=20.0,"), (" nload=1,", " nload=2,")]:
            deck = deck.replace(before, after)
    channels = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for index in range(39, 43) if args.series else [40]:
            write_snapshot(work, index=index, evolving=args.series, formatted=True)
        shutil.copyfile(FIXTURES / "harm/files.in", work / "files.in")
        for mode, count in [("RHO", 1), ("POLSYNCHTH", 4)]:
            inputs = deck.replace("ename='POLSYNCHTH'", f"ename='{mode}'")
            (work / "inputs.in").write_text(inputs.replace("nvals=1", f"nvals={count}"))
            (work / "grtrans.out").unlink(missing_ok=True)
            subprocess.run([args.grtrans.resolve()], cwd=work, check=True, stdout=subprocess.DEVNULL,
                           env={**os.environ, "OMP_NUM_THREADS": "1"})
            with fits.open(work / "grtrans.out") as hdus:
                assert len(hdus) == frames + 1
                channels.append(np.vstack([h.data.reshape(16, count) for h in hdus[1:]]))
    filename = "harm3d_formatted_series.txt" if args.series else "harm3d_formatted.txt"
    np.savetxt(args.output or FIXTURES / "fortran" / filename, np.column_stack(channels), fmt="%.17g")


if __name__ == "__main__":
    main()
