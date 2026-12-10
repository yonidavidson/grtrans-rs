"""Exercise positional f2py calls and the original in-memory camera layout."""
import inspect
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from pgrtrans import pgrtrans


def camera(root):
    # The shipped reference deck is a flat set of scalar or comma-separated
    # assignments in named blocks. Keep its actual scientific parameters.
    params = {}
    for line in (root/"reference/fixtures/sariaf/inputs.in").read_text().splitlines():
        if "=" not in line:
            continue
        key, value = line.strip().rstrip(",").split("=", 1)
        def number(s):
            s = s.strip()
            if s.startswith("'"):
                return s.strip("'")
            if s in ("T", "F"):
                return s == "T"
            return float(s) if any(c in s.lower() for c in ".e") else int(s)
        values = [number(v) for v in value.split(",")]
        params[key] = values[0] if len(values)==1 else values
    params.update(nn=[3,3,120], gridvals=[5.,15.,5.,15.], i2=9, nvals=4,
                  nmu=2, mumin=.45, mumax=.55, nfreq=2, fmax=4.6e11,
                  ename="MAXCOMP", iname="delo", epotherargs=[1.7,2.,.23,.77],
                  epcoefindx=params.pop("coefindx"), outfile="")
    return {k:params[k] for k in inspect.signature(pgrtrans.grtrans_main).parameters
            if k!="nepotherargs"}


def check_pgrtrans(root):
    from grtrans_python import run_image

    params = camera(root)
    data = np.loadtxt(root/"reference/fixtures/fortran/test_pgrtrans_api.txt").reshape(4,9,9)
    assert pgrtrans.ivals is None and pgrtrans.ab is None and pgrtrans.freqs is None
    pgrtrans.grtrans_main(*params.values(), len(params["epotherargs"]))
    try:
        assert pgrtrans.ivals.shape == (4,9,4)
        assert pgrtrans.ivals.flags.f_contiguous and pgrtrans.ab.flags.f_contiguous
        np.testing.assert_array_equal(pgrtrans.ab.T, data[0,:,3:5])
        np.testing.assert_allclose(pgrtrans.freqs, data[:2,0,2],rtol=1e-14)
        values = pgrtrans.ivals.transpose(2,1,0).copy()
        ref = data[:,:,5:]
        errors = np.abs(values-ref).sum(axis=1)/np.abs(ref).sum(axis=1)
        assert np.all(errors<1e-5),errors
        try:
            pgrtrans.grtrans_main(**params)
        except RuntimeError:
            pass
        else:
            raise AssertionError("expected occupied pgrtrans output")
    finally:
        pgrtrans.del_pgrtrans_data()
    assert pgrtrans.ivals is None and pgrtrans.ab is None and pgrtrans.freqs is None
    with TemporaryDirectory() as directory:
        for flag in (0,1):
            path=Path(directory)/("camera.fits" if flag else "camera.bin")
            pgrtrans.grtrans_main(**dict(params,cflag=flag,outfile=str(path)))
            assert path.stat().st_size>0
            np.testing.assert_array_equal(values,pgrtrans.ivals.transpose(2,1,0))
            if flag:
                assert path.read_bytes().startswith(b"SIMPLE")
            pgrtrans.del_pgrtrans_data()
    try:
        pgrtrans.grtrans_main(**params,nepotherargs=1)
    except ValueError as err:
        assert "nepotherargs" in str(err)
    else:
        raise AssertionError("expected inconsistent decomposition length")
    assert pgrtrans.ivals is None and pgrtrans.ab is None and pgrtrans.freqs is None
    _, image, _ = run_image(**params)
    np.testing.assert_array_equal(image.transpose(2,0,1),values)
