"""Allocation and array interface of the original class_geokerr Fortran module."""

import numpy as np
from grtrans_python._native import _geokerr_pixel, _geokerr_path, _geokerr_prompt

_PIXELS = (
    "aarr",
    "barr",
    "q2arr",
    "larr",
    "ufarr",
    "mufarr",
    "suarr",
    "smarr",
    "tpmarr",
    "tprarr",
)
_RAY = ("u", "mu", "dt", "dphi", "lam", "tpmi", "tpri")
_INTEGERS = {"tpmarr", "tprarr", "tpmi", "tpri"}
u0 = np.array(0.0)
offset = np.array(0.0)
ncase = np.array(0, dtype=np.int32)


def _allocate(names, size):
    if globals()[names[0]] is not None:
        raise ValueError("arrays are already allocated")
    if size <= 0:
        raise ValueError("array size must be positive")
    arrays = {
        name: np.zeros(size, dtype=np.int32 if name in _INTEGERS else np.float64)
        for name in names
    }
    globals().update(arrays)


def init_pix_data(npix):
    _allocate(_PIXELS, npix)


def del_pix_data():
    globals().update(dict.fromkeys(_PIXELS))


def init_geokerr_data(npts):
    _allocate(_RAY, npts)


def del_geokerr_data():
    globals().update(dict.fromkeys(_RAY))


def prompt_camera(avals=(1.0, 10.0, -10.0, 10.0), rcut=100.0):
    """Read the STANDARD=99 dialogue and return keywords for run_camera."""
    return _geokerr_prompt(avals, rcut)


def pixel(standard, a1, a2, b1, b2, rcut, nrotype, nro, nphi, nup, uout, mu0, a):
    if standard == 99:
        settings = prompt_camera((a1, a2, b1, b2), rcut)
        a1, a2, b1, b2 = settings["avals"]
        standard, nrotype, rcut = (
            settings["standard"],
            settings["nrotype"],
            settings["rcut"],
        )
        nro, nphi, nup = settings["n"]
        mu0, a = settings["mu0"], settings["a"]
    if aarr is None or len(aarr) != nro * nphi:
        raise ValueError("allocate nro*nphi pixels with init_pix_data")
    data = _geokerr_pixel(
        standard, a1, a2, b1, b2, rcut, nrotype, nro, nphi, nup, uout, mu0, a
    )
    for name in _PIXELS:
        globals()[name][:] = data[name]
    u0[...], offset[...] = data["u0"], data["offset"]


def call_geokerr(
    u0,
    uf,
    uout,
    mu0,
    muf,
    a,
    l,
    q2,
    alpha,
    beta,
    tpm,
    tpr,
    su,
    sm,
    nup,
    offset,
    phit,
    usegeor,
    mufill,
    kext,
    next,
):
    size = nup + next - 2 * kext if mufill else nup
    if u is None or len(u) != size:
        raise ValueError(
            "allocate the selected number of ray samples with init_geokerr_data"
        )
    data = _geokerr_path(
        u0,
        uf,
        uout,
        mu0,
        muf,
        a,
        l,
        q2,
        alpha,
        beta,
        tpm,
        tpr,
        su,
        sm,
        nup,
        offset,
        phit,
        usegeor,
        mufill,
        kext,
        next,
    )
    for name in _RAY:
        globals()[name][:] = data[name]
    ncase[...] = data["ncase"]


del_pix_data()
del_geokerr_data()
