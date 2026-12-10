"""Three-frame cameras immediately below an observer-time dump boundary."""
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from test_harmpi import options, write_harmpi
from test_iharm import write_iharm
from test_mb09 import write_mb09
from test_thickdisk import options as thickdisk_options, write_thickdisk


def cadence_camera(work, model):
    opts = options("RHO", 1, 3)
    spacing = {"HARMPI": 1, "IHARM": 20, "MB09": 2, "THICKDISK": 2}[model]
    for i in range(39, 43):
        if model == "HARMPI":
            write_harmpi(work, i, small=True, heated=True)
        elif model == "IHARM":
            write_iharm(work, i, True, True)
        elif model == "MB09":
            write_mb09(work, i)
        else:
            write_thickdisk(work, i)
    if model in ("THICKDISK", "MB09"):
        opts = thickdisk_options("grid", "RHO", 1, 3)
    opts.update(fname=model, dt=spacing * (1 - 2**-26))
    return opts


def check_snapshot_cadence(root):
    import grtrans_python as gt

    for model in ("HARMPI", "IHARM", "MB09", "THICKDISK"):
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            opts = cadence_camera(work, model)
            for key in ("fdfile", "fgfile", "fhfile"):
                if key in opts:
                    opts[key] = str(work / opts[key])
            _, image, _ = gt.run_image(**opts)
            actual = image[:, 0, :].T
            ref = np.loadtxt(root / "reference/fixtures/fortran" / f"cadence_{model.lower()}.txt").reshape(3, 16)
            np.testing.assert_array_equal(actual[0], actual[1])
            np.testing.assert_array_equal(ref[0], ref[1])
            assert np.any(ref[0] != ref[2]), model
            errors = np.abs(actual - ref).sum(axis=1) / np.abs(ref).sum(axis=1)
            assert np.all(errors < 5e-6), (model, errors)
