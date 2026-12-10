"""Compare the four standalone modules with the original f2py extensions.

Run this file with the original extensions on PYTHONPATH and --record PATH
to regenerate the reference. The normal wheel test reads the checked-in file.
"""
from pathlib import Path
import sys
import numpy as np
from calcgmin import calc_gmin
from calc_maxjutt import calc_maxjutt
from calc_maxcomp import calc_maxcomp
from sariaf import fluid_model_sariaf as sariaf


def sample():
    theta = np.array([[0.04, 0.2], [2.0, 5.0]])
    eta = np.array([[0.005, 0.01], [0.02, 0.1]])
    cutoff, fraction = calc_gmin.calc_gmin_subroutine(3.0, theta, eta)
    assert cutoff.shape == fraction.shape == (4,)
    assert cutoff.dtype == fraction.dtype == np.float64
    yield "cutoff", np.column_stack((cutoff, fraction))

    plasma = (np.linspace(80e9, 320e9, 8)[::2], [1e6, 2e6, 4e6, 1e7],
              [15, 30, 50, 80], [5e10, 8e10, 1e11, 2e11], [0.4, 0.8, 1.0, 1.4])
    args = [0.5, 0.2, 0.3, 0.5]
    total = calc_maxjutt.calc_maxjutt_subroutine(*plasma, maxjutt_args=args)
    assert total.shape == (4, 11) and total.dtype == np.float64 and total.flags.f_contiguous
    yield "maxjutt", total
    for selection in [0, 1, 2.9, 3, 4]:
        selected = calc_maxcomp.calc_maxcomp_subroutine(*plasma, [args[0], selection, *args[1:]])
        assert selected.flags.f_contiguous
        yield f"maxcomp_{selection}", selected

    sariaf.init_sariaf(n0=3e7)
    assert sariaf.riaf_t0 == sariaf.riaf_beta == 0
    for geometry in [0, 1]:
        sariaf.init_sariaf(3e7, 1.7e11, 8e4, 2.9, 10.0, geometry)
        beta = sariaf.riaf_beta
        sariaf.riaf_beta = 8.5
        assert beta.shape == () and beta.dtype == np.float32 and beta == 8.5
        sariaf.riaf_pnth[...] = 3.125
        values = sariaf.sariaf_vals(a=0.6, mu=[-0.6, -0.1, 0.25, 0.8], riaf_u=[0.1, 0.15, 0.2, 0.3])
        assert len(values) == 8 and values[-1] == geometry
        assert all(a.dtype == np.float32 and a.shape == (4,) for a in values[:-1])
        yield f"sariaf_{geometry}", np.column_stack(values[:-1])
        sariaf.del_sariaf()
        assert sariaf.riaf_beta == 8.5


def check_electron_modules(root):
    reference = root / "reference/fixtures/fortran/python_electrons.txt"
    with reference.open() as f:
        for name, result in sample():
            assert f.readline().strip() == name
            expected = np.array([[float(v) for v in f.readline().split()] for _ in result])
            assert np.all(np.isfinite(result))
            tolerance = 2e-6 if name.startswith("sariaf") else (1e-12 if name == "cutoff" else 2e-8)
            np.testing.assert_allclose(result, expected, rtol=tolerance, atol=1e-300, err_msg=name)
        assert not f.read().strip()
    for theta, etas in [(0.4, 0.02), ([], [])]:
        out, frac = calc_gmin.calc_gmin_subroutine(3, theta, etas)
        assert out.shape == frac.shape == (np.size(theta),)
    try:
        calc_gmin.calc_gmin_subroutine(3.0, [0.1, 0.2], [0.01])
    except ValueError:
        pass
    else:
        raise AssertionError("different sample counts accepted")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--record":
        with Path(sys.argv[2]).open("w") as f:
            for name, result in sample():
                print(name, file=f)
                np.savetxt(f, result, fmt="%.17e")
    else:
        check_electron_modules(Path(__file__).resolve().parents[2])
