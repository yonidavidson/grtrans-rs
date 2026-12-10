"""The pgrtrans.f90 module interface, backed by the Rust camera driver."""
from threading import RLock

import numpy as np
from grtrans_python._native import _pgrtrans_camera

ab = ivals = freqs = None
_lock = RLock()


def grtrans_main(
    standard, mumin, mumax, nmu, phi0, spin, uout, uin, rcut, nrotype, gridvals, nn, i1,
    i2, fname, dt, nt, nload, nmdot, mdotmin, mdotmax, ename, mbh, nfreq, fmin, fmax,
    muval, gmin, gmax, p1, p2, jetalpha, stype, use_geokerr, nvals, iname, cflag, extra,
    debug, outfile, fdfile, fhfile, fgfile, fsim, fnt, findf, fnfiles, fjonfix, fnw,
    fnfreq_tab, fnr, foffset, fdindf, fmagcrit, frspot, fr0spot, fn0spot, ftscl, frscl,
    fwmin, fwmax, ffmin, ffmax, frmax, fsigt, ffcol, fmdot, fnscl, fnnthscl, fnnthp, fbeta,
    fbl06, fnp, ftp, frin, frout, fthin, fthout, fphiin, fphiout, fscalefac, sigcut,
    epcoefindx, epotherargs, nepotherargs=None
):
    """Run a camera and populate ab, ivals and freqs in upstream axis order."""
    global ab, ivals, freqs
    parameters = locals().copy()
    if nepotherargs is None:
        parameters["nepotherargs"] = len(epotherargs)
    # f2py accepts integer logical arguments as well as booleans.
    parameters["use_geokerr"] = bool(use_geokerr)
    with _lock:
        if ivals is not None:
            raise RuntimeError("call del_pgrtrans_data() before the next grtrans_main()")
        xy, image, nu = _pgrtrans_camera(parameters)
        ab, ivals, freqs = xy.T, np.asfortranarray(image.transpose(1, 0, 2)), nu


def del_pgrtrans_data():
    """Release the module's references to the previous camera arrays."""
    global ab, ivals, freqs
    with _lock:
        ab = ivals = freqs = None
