"""Standalone synchrotron reference generator and wheel comparison."""
from pathlib import Path
import sys
import numpy as np
from polsynchemis import polsynchemis as pol


def sample():
    nu = np.array([60e9, 120e9, 250e9, 600e9])
    n = np.array([1e6, 2e6, 1.2e6, 2.4e6])
    b = np.array([12., 20., 24., 50.])
    t = np.array([4e10, 8e10, 1.6e11, 3.2e11])
    angle = np.array([0.6, 0.8, 1.4, 2.1])
    p = np.array([2.7, 3.2, 3.5, 5.0])
    power = (nu, n, b, angle, p, [5, 8, 11, 14], 1e5)
    assert pol.gxvals is None
    pol.initialize_polsynchpl(1)
    assert pol.ypvals is None
    # Upstream assigns only I emission and I absorption in this routine.
    scalar = pol.synchpl(*power)
    yield "synchpl", scalar[:, [0, 4]]
    pol.del_polsynchpl(1)
    pol.initialize_polsynchpl(4)
    names = ("gxvals", "gyvals", "xvals", "yavals", "ypvals", "yvvals", "yapvals", "yavvals")
    for name in names:
        a = getattr(pol, name)
        yield name, a[[0, 1, len(a)//2, -2, -1]]
    x = np.array([1e-7, 0.01, 1.3, 300.])
    for grid, methods in [(pol.gxvals, (pol.gxnum,)), (pol.xvals, (pol.gpnum, pol.gvnum, pol.ganum, pol.gapnum, pol.gavnum))]:
        ix, iy = pol.find_inds_gxp(x, p, grid)
        assert ix.dtype == iy.dtype == np.int32
        yield "indices", np.column_stack((ix, iy))
        for i, method in enumerate(methods):
            yield f"lookup{i}", method(x, p, ix, iy)
    yield "interp", pol.interp_gxp([1.5, 5.], [3., 5.], [1, 2], [0, 1], np.log([1, 2, 8]), np.log([2, 5, 6, 7, 9, 10]))
    for name, args in [
        ("polsynchpl", power), ("polsynchth", (nu, n, b, t, angle)),
        ("sympolemisth", (nu, n, b, t, angle)), ("synchemis", (nu, n, b, t)),
        ("synchemisnoabs", (nu, n, b, t)),
        ("synchbinemis", (nu, np.arange(1, 13).reshape(3, 4).T * 1e7, b, angle,
                          [20., 60., 150.], [10., 35., 90.])),
    ]:
        result = getattr(pol, name)(*args)
        assert result.dtype == np.float64 and result.shape == (4, 11) and result.flags.f_contiguous
        yield name, result
    pol.gyvals[:] += np.log(1.25)
    yield "edited_table", pol.polsynchpl(*power)
    pol.del_polsynchpl(4)
    assert all(getattr(pol, name) is None for name in names)
    yield "planck", pol.bnu(T=t, nu=[1e3, 120e9, 1e18, 1e30])


def check_polsynchemis(root):
    path = root / "reference/fixtures/fortran/python_polsynchemis.txt"
    with path.open() as f:
        for name, result in sample():
            assert f.readline().strip() == name
            expected = np.fromstring(f.readline(), sep=" ").reshape(result.shape)
            assert np.all(np.isfinite(result))
            np.testing.assert_allclose(result, expected, rtol=2e-8, atol=1e-300, err_msg=name)
        assert not f.read().strip()


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--record":
        with Path(sys.argv[2]).open("w") as f:
            for name, values in sample():
                print(name, file=f)
                print(" ".join(f"{x:.17e}" for x in values.ravel()), file=f)
    else:
        check_polsynchemis(Path(__file__).resolve().parents[2])
