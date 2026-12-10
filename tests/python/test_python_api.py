"""Python API smoke test for grtrans-rs.

Run after building/installing the wheel (maturin develop or pip install of a
built wheel):

    python tests/python/test_python_api.py

Compares a THINDISK image against the regenerated upstream reference.
"""
import os
import struct
import sys
import tempfile
from pathlib import Path

import numpy as np

import grtrans_python as gt
from test_chandra_table import check_chandra_table
from test_harm3d import check_harm3d
from test_electron_modules import check_electron_modules
from test_geokerr_api import check_geokerr_api
from test_iharm import check_iharm
from test_thickdisk import check_thickdisk
from test_harmpi import check_harmpi
from test_snapshot_cadence import check_snapshot_cadence
from test_mb09 import check_mb09, split_sequential_records
from test_koral import check_koral
from test_transfer_operators import check_transfer_operators
from test_transfer_session import check_transfer_session
from test_polsynchemis import check_polsynchemis
from test_pgrtrans_api import check_pgrtrans
from test_harm_moving import check_moving_harm
from test_harm_series import check_harm_time_window


def check_geodebug(camera):
    # The upstream debug path is relative to the process working directory.
    with tempfile.TemporaryDirectory() as tmp:
        previous = Path.cwd()
        try:
            os.chdir(tmp)
            options = {**camera, "debug": 1, "ename": "BB", "nvals": 1, "nn": [2, 2, 1],
                       "nmu": 1, "nfreq": 2, "fmax": 4.82e16, "i2": 3}
            gt.run_image(**options)
            dump = Path("geodebug.out")
            rows = [np.fromstring(line, sep=" ") for line in dump.read_text().splitlines()]
            assert len(rows) == 64 and rows[0][0] == 1 and rows[50].size == 3
            assert rows[0][8] == rows[63][0] and rows[63][0] > 0
            assert all(rows[j][0] == 0 for j in [30, 31, 32, 33, 34, 35, 37, 38, 39, 40])
            last = {**options, "i1": 3, "nfreq": 1, "fmin": options["fmax"]}
            gt.run_image(**last)
            single = [np.fromstring(line, sep=" ") for line in dump.read_text().splitlines()]
            for actual, expected in zip(single, rows):
                np.testing.assert_allclose(actual, expected, rtol=1e-13, equal_nan=True)
            dump.unlink()
            dump.mkdir()
            try:
                gt.run_image(**last)
            except ValueError as error:
                assert "geodebug.out" in str(error)
            else:
                raise AssertionError("expected an output path error")
            assert not list(Path(".").glob(".geodebug.*.tmp"))
        finally:
            os.chdir(previous)


def check_numdisk(camera):
    # Eight radii per azimuth. One unformatted record per dimension, then
    # radius, azimuth and temperature arrays together in a third record.
    n = 8
    j, i = np.indices((n, n))
    arrays = np.stack([2.0 ** i, j * 2 * np.pi / (n - 1), 1e5 * (2 + i + 2 * j)])
    with tempfile.TemporaryDirectory() as wd:
        path = Path(wd) / "temperature.bin"
        for endian in ("<", ">"):
            def record(data):
                marker = struct.pack(endian + "I", len(data))
                return marker + data + marker

            path.write_bytes(2 * record(struct.pack(endian + "I", n))
                             + record(arrays.astype(endian + "f4").tobytes()))
            params = {**camera, "fname": "NUMDISK", "nn": [4, 4, 1],
                      "gridvals": [6, 12, 6, 12], "nmu": 1, "fdfile": str(path),
                      "ftscl": 2.0, "frscl": 0.5}
            _, image, _ = gt.run_image(**params)
            # Original c76cb11, BBPOL, 2.41e16 Hz. Compare four distinct rays.
            np.testing.assert_allclose(image[[0, 5, 10, 15], :, 0], [
                [21.97197914, -0.37606063, -0.34222442, 0],
                [24.43937683, -0.53602362, -0.31449971, 0],
                [29.64066124, -0.74979937, -0.32668644, 0],
                [30.28453827, -0.84131736, -0.29265580, 0],
            ], rtol=1e-5)
            split_path = Path(wd) / "split_table"
            split_sequential_records(path, split_path, endian)
            _, chained, _ = gt.run_image(**dict(params, fdfile=str(split_path)))
            np.testing.assert_array_equal(chained, image)
        path.write_bytes(path.read_bytes()[:-4])
        try:
            gt.run_image(**params)
        except ValueError as error:
            assert "NUMDISK" in str(error) and "record marker" in str(error)
        else:
            raise AssertionError("truncated NUMDISK table accepted")


def main() -> int:
    root = Path(__file__).resolve().parents[2]
    check_electron_modules(root)
    check_polsynchemis(root)
    check_transfer_operators(root)
    check_transfer_session(root)
    print("grtrans_python version:", gt.version())

    try:
        gt.run_image(fname="BOX")
    except ValueError as error:
        assert 'unsupported fluid model fname="BOX"' in str(error)
    else:
        raise AssertionError("an unsupported fluid model produced an image")

    # Direct Fortran CLI results for off-axis THINDISK pixels, at one frequency.
    camera = dict(fname="THINDISK", ename="BBPOL", nvals=4, nfreq=1, fmin=2.41e16,
                  standard=2, spin=0.9, mumin=0.26, mumax=0.26, uout=0.01,
                  gridvals=[6, 10, 6, 10], mbh=10)
    check_chandra_table(root, camera)
    check_numdisk(camera)
    check_geodebug(camera)
    check_harm_time_window(root)
    check_moving_harm(root)
    check_harm3d(root)
    check_koral(root)
    check_iharm(root)
    check_thickdisk(root)
    check_harmpi(root)
    check_snapshot_cadence(root)
    check_mb09(root)
    check_geokerr_api(root)
    check_pgrtrans(root)
    _, single, _ = gt.run_image(**camera, nn=[1, 1, 1])
    np.testing.assert_allclose(single[0, 0, 0], 35.08245, rtol=1e-5)
    _, full, _ = gt.run_image(**camera, nn=[2, 2, 1], i2=10000)
    _, diagnostics, _ = gt.run_image(**camera, nn=[2, 2, 1], i2=4, nmu=1, extra=1)
    assert diagnostics.shape == (4, 11, 1)
    np.testing.assert_array_equal(diagnostics[:, :4], full[:, :, :1])
    expected = np.loadtxt(root / "reference/fixtures/fortran/diagnostics_thindisk.txt")
    np.testing.assert_allclose(diagnostics[:, 4:, 0], expected[:4, 4:], rtol=1e-6)
    _, last, _ = gt.run_image(**camera, nn=[2, 2, 1], i1=4, i2=4)
    np.testing.assert_allclose(full[:, 0, 0], [39.78287, 36.306065, 33.203636, 30.882088], rtol=1e-5)
    np.testing.assert_array_equal(last[:3], 0)
    np.testing.assert_array_equal(last[3], full[3])

    for overrides, message in (
        (dict(stype="typo"), "unsupported source type"),
        (dict(i1=0), "pixel range"),
        (dict(i2=0), "pixel range"),
        (dict(i1=3, i2=2), "pixel range"),
        (dict(i1=5), "pixel range"),
        (dict(nn=[2, 0, 1]), "positive dimensions"),
        (dict(nn=[-2, 2, 1]), "positive dimensions"),
        (dict(nn=[2, 2, 0]), "positive dimensions"),
    ):
        try:
            gt.run_image(**{**camera, "nn": [2, 2, 1], **overrides})
        except ValueError as error:
            assert message in str(error)
        else:
            raise AssertionError(f"invalid camera inputs accepted: {overrides}")

    # A static disk repeats at every time sample, with frequency varying fastest.
    _, frames, frame_nu = gt.run_image(**{**camera, "nn": [1, 1, 1], "nt": 3, "nmu": 1,
                                        "nfreq": 2, "fmax": 2 * camera["fmin"]})
    assert frames.shape == (1, 4, 6)
    np.testing.assert_array_equal(frame_nu, np.tile(frame_nu[:2], 3))
    assert frame_nu[0] < frame_nu[1]
    np.testing.assert_array_equal(frames, np.tile(frames[:, :, :2], (1, 1, 3)))
    for flags in ([1] * 6, [2] * 7):
        try:
            gt.run_image(**camera, coefindx=flags)
        except ValueError as error:
            assert "coefindx" in str(error)
        else:
            raise AssertionError(f"invalid coefindx accepted: {flags}")

    # c76cb11 SARIAF reference deck with a polarized power-law tail and DELO.
    _, tail, _ = gt.run_image(
        fname="SARIAF", ename="POLSYNCHPL", stype="tail", iname="delo",
        nvals=4, nfreq=1, nmu=1, nn=[6, 6, 200], i2=36, fmin=2.3e11, fmax=2.3e11,
        standard=1, nrotype=2, spin=0.9375, mumin=0.6428, mumax=0.6428,
        phi0=-0.5, uout=0.01, gridvals=[-15, 15, -15, 15], mbh=6.2e8,
        ftscl=1.7e11, fnscl=3e7, fnnthscl=8e4, fnnthp=2.9, fbeta=10.0,
        muval=0.25, p1=3.5, p2=3.0, jetalpha=0.02, gmax=100.0,
    )
    np.testing.assert_allclose(tail[:, :, 0].sum(axis=0, dtype=np.float64),
                               [0.0085864087, -0.00092448815, 0.00072845133, -0.00029560186],
                               rtol=1e-5)

    # single geodesic ray
    x, k, lam = gt.geodesic_ray(
        alpha=-10.4, beta=-9.75, mu0=0.6428, spin=0.9375, standard=1, uout=0.04, nup=25
    )
    assert x.shape == (27, 4) and k.shape == (27, 4) and lam.shape == (27,)
    assert np.all(np.isfinite(x)) and np.all(np.isfinite(k))

    # THINDISK image vs upstream reference
    ab, ivals, nu = gt.run_image(
        fname="THINDISK", nfreq=25, nmu=1, fmin=2.41e16, fmax=6.31e18,
        ename="BBPOL", nvals=4, spin=0.9, standard=2, nn=[100, 100, 1],
        uout=0.01, mbh=10, mumin=0.26, mumax=0.26, gridvals=[-21, 21, -21, 21],
    )
    assert ab.shape == (10000, 2)
    assert ivals.shape == (10000, 4, 25)
    assert nu.shape == (25,)

    ref = np.fromfile(
        root / "reference/fixtures/thindisk/ivals.f64.bin", dtype="<f8"
    ).reshape(10000, 4, 25)
    err = np.abs(ivals - ref).sum() / np.abs(ref).sum()
    print(f"THINDISK relative error via Python API: {err:.3e}")
    if err >= 1e-2:
        print("FAILED: error above upstream tolerance")
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
