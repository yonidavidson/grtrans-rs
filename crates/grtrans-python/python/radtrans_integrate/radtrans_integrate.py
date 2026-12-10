"""Transfer operators from the standalone GRTRANS f2py module."""
import sys
from types import ModuleType

import numpy as np
from grtrans_python import _native as rust
from grtrans_python._vectors import vector


def _array(matrix):
    return np.asfortranarray(matrix, dtype=np.float64)


def opacity_matrix(a, p):
    return rust._opacity(_array(a), _array(p))


def calc_O(a, rho, dx, identity):
    return tuple(map(_array, rust._calc_o(a, rho, dx, identity)))


def imatrix_4_single(a):
    return _array(rust._imatrix(a))


def invert_delo_matrix_single(F, G, Kp, identity):
    return tuple(map(_array, rust._invert_thick(F, G, Kp, identity)))


def invert_delo_matrix_thin_single(dx, K0, ki, delta, identity):
    return tuple(map(_array, rust._invert_thin(dx, K0, ki, delta, identity)))


def calc_delo_P_single(imatrix, F, G, Sp, Sp1):
    return _array(rust._source_thick(imatrix, F, G, Sp, Sp1))


def calc_delo_Q_single(imatrix, E, F, G, Kp1, identity):
    return _array(rust._prop_thick(imatrix, E, G, Kp1, identity))


def calc_delo_P_thin_single(imatrix, dx, j, j1, ki, ki1):
    return _array(rust._source_thin(imatrix, dx, j, j1, ki))


def calc_delo_Q_thin_single(imatrix, dx, ki, ki1, K1, identity):
    return _array(rust._prop_thin(imatrix, dx, ki, K1, identity))


def _check_neq(neq, size):
    if neq is not None and neq != size:
        raise ValueError(f"expected neq={size}")


def radtrans_rhs_form(j, K, I, neq=None):
    _check_neq(neq, 4)
    return _array(rust._rhs(j, K, I, False))


def radtrans_rhs_form_sph(j, K, I, neq=None):
    _check_neq(neq, 4)
    return _array(rust._rhs(j, K, I, True))


def radtrans_rhs_form_npol(j, K, I, neq=None):
    _check_neq(neq, 1)
    j, k, i = (vector(v).item() for v in (j, K, I))
    return _array([rust._scalar_rhs(j, k, i)])


def _padded(jac, nrowpd):
    size = len(jac)
    if nrowpd < size:
        raise ValueError("nrowpd is smaller than the number of equations")
    out = np.zeros((nrowpd, size), order="F")
    out[:size] = jac
    return out


def radtrans_jac_form(j, K, nrowpd, neq=None):
    _check_neq(neq, 4)
    return _padded(rust._jac(j, K, [0.0]*4, False, False), nrowpd)


def radtrans_jac_form_npol(j, K, nrowpd, neq=None):
    _check_neq(neq, 1)
    return _padded([[-vector(K).item()]], nrowpd)


def radtrans_jac_form_sph(j, K, I, nrowpd, neq=None):
    _check_neq(neq, 4)
    return _padded(rust._jac(j, K, I, True, False), nrowpd)


def radtrans_jac_form_sph_old(j, K, I, nrowpd, neq=None):
    _check_neq(neq, 4)
    return _padded(rust._jac(j, K, I, True, True), nrowpd)


# f2py's --lower mode folds the mixed-case source identifiers.
calc_o = calc_O
calc_delo_p_single = calc_delo_P_single
calc_delo_q_single = calc_delo_Q_single
calc_delo_p_thin_single = calc_delo_P_thin_single
calc_delo_q_thin_single = calc_delo_Q_thin_single


# The original extension exposes Fortran module storage to its callers.

_integer_fields = dict(lindx=25, nequations=0, nptstot=0, npts=0, nptsout=0,
                       iflag=0, IS_LINEAR_STOKES=1, maxsteps=100000)
_real_fields = dict(ortol=1e-6, oatol=1e-8, hmax=10., MAX_TAU=0.,
                    MAX_TAU_DEFAULT=10., thin=1e-2, sphtolfac=1.)
_buffers = ("KK", "jj", "intensity", "PP", "s", "ss", "s0", "tau",
            "stokesq", "stokesu", "stokesv", "QQ", "imm", "OO")
_aliases = {name.lower(): name for name in (*_buffers, *_integer_fields, *_real_fields)
            if name != name.lower()}
globals().update({key: np.array(value, dtype=np.int32) for key, value in _integer_fields.items()})
globals().update({key: np.array(value, dtype=np.float64) for key, value in _real_fields.items()})
globals().update(dict.fromkeys(_buffers))
stats = np.zeros(4, dtype=np.int32)


class _Module(ModuleType):
    def __getattr__(self, name):
        if name in _aliases:
            return getattr(self, _aliases[name])
        raise AttributeError(name)

    def __setattr__(self, name, value):
        key = _aliases.get(name, name)
        current = self.__dict__.get(key)
        if isinstance(current, np.ndarray) and value is not None:
            if current.ndim and np.shape(value) != current.shape:
                raise ValueError(f"{key} expects shape {current.shape}")
            current[...] = value
        else:
            super().__setattr__(key, value)


sys.modules[__name__].__class__ = _Module


def init_radtrans_integrate_data(riflag, rneq, gnpts, rnpts, maxtau=0., hm=0., oa=0.,
                                ort=0., th=0., maxst=0):
    if intensity is not None:
        raise RuntimeError("release the previous transfer session before initializing")
    if rneq not in (1, 4) or riflag not in range(4) or gnpts < 1 or not 0 <= rnpts <= gnpts:
        raise ValueError("expected mode 0–3, one or four equations and a valid output length")
    for field, value in ((nequations, rneq), (npts, gnpts), (iflag, riflag), (nptsout, rnpts),
                         (MAX_TAU, maxtau), (hmax, hm), (oatol, oa), (ortol, ort),
                         (thin, th), (maxsteps, maxst)):
        field[...] = value
    shapes = dict(s=gnpts, s0=gnpts, ss=gnpts, tau=gnpts, jj=(gnpts, rneq),
                  KK=(gnpts, 1+rneq*(rneq-1)//2), intensity=(rneq, gnpts))
    if riflag == 1:
        shapes.update(PP=(gnpts, rneq), QQ=(gnpts, rneq, rneq), imm=(gnpts, rneq, rneq))
    if riflag == 3:
        shapes.update(stokesq=gnpts, stokesu=gnpts, stokesv=gnpts)
    globals().update({key: np.zeros(shape, order="F") for key, shape in shapes.items()})


def del_radtrans_integrate_data():
    globals().update(dict.fromkeys(_buffers))


def radtrans_integrate_formal(x, j, a, rho):
    intensity[...] = rust._formal(x, _array(j), _array(a), _array(rho))


def radtrans_integrate_quadrature(s, j, K):
    intensity[0, :] = rust._quadrature(s, j, K, tau)


def radtrans_integrate_delo(x, tau, j, a, rho, P, Q, im):
    outputs = rust._delo(x, tau, _array(j), _array(a), _array(rho), float(thin))
    intensity[...] = outputs[0]
    for buf, values in zip((P, Q, im), outputs[1:]):
        buf[:-1] = values


def radtrans_integrate_lsoda():
    spherical = nequations == 4 and IS_LINEAR_STOKES != 1
    factor = float(sphtolfac) if spherical else 1.
    controls = (float(oatol)*factor, float(ortol)*factor, float(hmax), int(maxsteps),
                float(MAX_TAU), int(nptstot))
    values, first, end, counts, index = rust._lsoda_ray(s0, s, jj, KK, tau, spherical, controls)
    interval = slice(first, end)
    intensity[:, interval] = values[:, interval]
    ss[:] = s0[::-1]
    s[interval] = s[interval][::-1]
    nptsout[...] = end
    stats[:] = counts
    if index is not None:
        lindx[...] = index
    if spherical:
        for buf, row in zip((stokesq, stokesu, stokesv), values[1:]):
            buf[interval] = row[interval]


def integrate(sinput, ej, eK, tauin, rnpts):
    inputs = [(s, sinput), (jj, ej), (KK, eK), (tau, tauin)]
    if intensity is None or any(np.shape(src) != dst.shape for dst, src in inputs):
        raise ValueError("initialize the transfer session with matching ray dimensions")
    for dst, src in inputs:
        dst[...] = src
    s0[:] = ss[:] = s
    intensity.fill(0.)
    if iflag in (0, 3):
        IS_LINEAR_STOKES[...] = int(iflag == 0)
        radtrans_integrate_lsoda()
    elif nequations == 1:
        radtrans_integrate_quadrature(s, jj[:, 0], KK[:, 0])
    elif iflag == 1:
        radtrans_integrate_delo(s, tau, jj, KK[:, :4], KK[:, 4:], PP, QQ, imm)
    else:
        radtrans_integrate_formal(s, jj, KK[:, :4], KK[:, 4:])
    if isinstance(rnpts, np.ndarray):
        rnpts[...] = nptsout


def radtrans_aux(neq, lam):
    _check_neq(neq, int(nequations))
    j, k, index = rust._aux(ss, lam, int(lindx), jj, KK)
    lindx[...] = index
    return _array(j), _array(k)


def radtrans_lsoda_calc_rhs(lam, I, neq=None):
    return radtrans_rhs_form(*radtrans_aux(4, lam), I, neq)


def radtrans_lsoda_calc_rhs_sph(lam, I, neq=None):
    return radtrans_rhs_form_sph(*radtrans_aux(4, lam), I, neq)


def radtrans_lsoda_calc_rhs_npol(lam, I, neq=None):
    return radtrans_rhs_form_npol(*radtrans_aux(1, lam), I, neq)


def radtrans_lsoda_calc_jac(lam, I, ml, mu, nrowpd, neq=None):
    return radtrans_jac_form(*radtrans_aux(4, lam), nrowpd, neq)


def radtrans_lsoda_calc_jac_sph(lam, I, ml, mu, nrowpd, neq=None):
    return radtrans_jac_form_sph(*radtrans_aux(4, lam), I, nrowpd, neq)


def radtrans_lsoda_calc_jac_npol(lam, I, ml, mu, nrowpd, neq=None):
    return radtrans_jac_form_npol(*radtrans_aux(1, lam), nrowpd, neq)
