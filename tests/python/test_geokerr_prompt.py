"""Exercise the original stdin dialogue through the installed Python extension."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def dialogue(kind):
    grid = "15" if kind == 1 else "-9 9 -8 8"
    return f"1\n0.9375\n2\n0.5\n{kind}\n{grid}\n3 3\n24\n1\nsaved.in\n1\n"


def check_prompt(root):
    ref = np.loadtxt(root / "reference/fixtures/fortran/geokerr_prompt.txt").reshape(
        2, 9, 12
    )
    for kind in (1, 2):
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            subprocess.run(
                [sys.executable, str(Path(__file__).resolve())],
                cwd=work,
                input=dialogue(kind),
                text=True,
                capture_output=True,
                check=True,
            )
            actual = np.load(work / "actual.npy")
            np.testing.assert_allclose(actual, ref[kind - 1], atol=2e-12, rtol=2e-13)
            values = [
                [float(x) for x in row.split()]
                for row in (work / "saved.in").read_text().splitlines()
            ]
            assert values == [
                [1],
                [0.5],
                [0.9375],
                [15 if kind == 1 else 100],
                [kind],
                [3, 10, -9, 9] if kind == 1 else [-9, 9, -8, 8],
                [3, 3, 24],
            ]


if __name__ == "__main__":
    from geokerr import class_geokerr as geo

    geo.init_pix_data(9)
    geo.pixel(99, 3.0, 10.0, -9.0, 9.0, 100.0, 2, 3, 3, 24, 0.01, 0.5, 0.9375)
    np.save(
        "actual.npy",
        np.column_stack(
            [
                geo.aarr,
                geo.barr,
                geo.q2arr,
                geo.larr,
                geo.ufarr,
                geo.mufarr,
                geo.suarr,
                geo.smarr,
                geo.tpmarr,
                geo.tprarr,
                np.full(9, geo.u0),
                np.full(9, geo.offset),
            ]
        ),
    )
    geo.del_pix_data()
