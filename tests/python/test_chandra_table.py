"""Local BBPOL atmosphere tables through the installed camera interface."""
from contextlib import ExitStack
import os
from pathlib import Path
import tempfile

import grtrans_python as gt
import numpy as np


def check_chandra_table(root, camera):
    native = np.loadtxt(root / "reference/fixtures/fortran/chandra_camera.txt").reshape(2, 2, 9, 4)
    options = {**camera, "gridvals": [6, 14, 6, 14], "nn": [3, 3, 1], "i2": 9,
               "nmu": 1, "nfreq": 2, "fmax": 4.82e16, "phi0": -.5}
    with tempfile.TemporaryDirectory() as tmp, ExitStack() as stack:
        stack.callback(os.chdir, Path.cwd())
        os.chdir(tmp)
        default = gt.run_image(**options)[1]
        table = Path("ch24_vals.txt")
        for kind, expected in zip(["ascending", "descending"], native):
            table.write_bytes((root / f"reference/upstream/chandra_{kind}.dat").read_bytes())
            actual = gt.run_image(**options)[1].transpose(2, 0, 1)
            print(f"{kind} BBPOL table max absolute Stokes error: {np.max(np.abs(actual-expected)):.5g}")
            np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-7)
        for invalid in ["4\n0 1\n", "2\n0 0\n1 2\n0 .1\n"]:
            table.write_text(invalid)
            try:
                gt.run_image(**options)
            except ValueError as exc:
                assert table.name in str(exc)
            else:
                raise AssertionError("invalid BBPOL atmosphere table accepted")
        table.unlink()
        np.testing.assert_array_equal(gt.run_image(**options)[1], default)
