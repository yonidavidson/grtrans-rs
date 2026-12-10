"""Standalone polarized synchrotron coefficients and editable interpolation tables."""
import numpy as np
from grtrans_python._native import (
    _bnu, _gxp_indices, _gxp_interp, _powerlaw, _synch_bins, _synch_tables, _synch_thermal,
)
from grtrans_python._vectors import vector

_names = ("gxvals", "gyvals", "xvals", "yavals", "ypvals", "yvvals", "yapvals", "yavvals")
gxvals = gyvals = xvals = yavals = ypvals = yvvals = yapvals = yavvals = None


def initialize_polsynchpl(n):
    if gxvals is None:
        names = _names if n > 1 else _names[:4]
        globals().update(zip(names, _synch_tables()))


def del_polsynchpl(n):
    for name in (_names if n > 1 else _names[:4]):
        globals()[name] = None


def find_inds_gxp(x, p, xv):
    return _gxp_indices(vector(x), vector(p), vector(xv))


def interp_gxp(x, p, ix, iy, xv, yv):
    if xv is None or yv is None:
        raise ValueError("initialize the interpolation tables first")
    return _gxp_interp(vector(x), vector(ix, np.int32), vector(iy, np.int32), vector(xv), vector(yv))


def gxnum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, gxvals, gyvals)


def gpnum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, xvals, ypvals)


def gvnum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, xvals, yvvals)


def ganum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, xvals, yavals)


def gapnum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, xvals, yapvals)


def gavnum(x, p, ix, iy):
    return interp_gxp(x, p, ix, iy, xvals, yavvals)


def _power(polarized, samples, gmax):
    tables = tuple(vector(v) if v is not None else np.empty(0) for v in (globals()[k] for k in _names))
    return _powerlaw(polarized, tuple(map(vector, samples)), gmax, tables)


def polsynchpl(nu, nnth, b, th, p, gmin, gmax):
    return _power(True, (nu, nnth, b, th, p, gmin), gmax)


def synchpl(nu, nnth, b, th, p, gmin, gmax):
    return _power(False, (nu, nnth, b, th, p, gmin), gmax)


def polsynchth(nu, n, b, t, theta):
    return _synch_thermal("polsynchth", tuple(map(vector, (nu, n, b, t))), vector(theta))


def sympolemisth(nu, n, b, t, theta):
    return _synch_thermal("sympolemisth", tuple(map(vector, (nu, n, b, t))), vector(theta))


def synchemis(nu, n, B, T):
    return _synch_thermal("synchemis", tuple(map(vector, (nu, n, B, T))), None)


def synchemisnoabs(nu, n, T, B):
    # The upstream wrapper passes its third argument to synchemis as field strength.
    return _synch_thermal("synchemisnoabs", tuple(map(vector, (nu, n, T, B))), None)


def bnu(T, nu):
    return _bnu(vector(T), vector(nu))


def synchbinemis(nu, n, B, theta, gammas, delta_gammas):
    return _synch_bins(vector(nu), np.ascontiguousarray(n, dtype=np.float64),
                       vector(B), vector(theta), vector(gammas), vector(delta_gammas))
