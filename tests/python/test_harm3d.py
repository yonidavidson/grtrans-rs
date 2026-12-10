"""Generate a Chris White HARM3D snapshot and compare the camera with c76cb11."""
from pathlib import Path
import tempfile

import numpy as np


def write_snapshot(directory, field_scale=1.0, *, index=40, evolving=False, formatted=False):
    # Axisymmetric velocity field with an azimuth-dependent density and field.
    nx, ny, nz = 12, 8, 6
    spin = 0.9375
    x1, x2, phi = np.meshgrid(np.linspace(np.log(2.6), np.log(150), nx),
                              (np.arange(ny) + .5) / ny,
                              (np.arange(nz) + .5) * 2 * np.pi / nz, indexing="ij")
    r = np.exp(x1)
    theta = np.pi * x2
    sin2 = np.sin(theta) ** 2
    sigma = r**2 + spin**2 * np.cos(theta)**2
    delta = r**2 - 2*r + spin**2
    gtt = -(1 - 2*r / sigma)
    gtphi = -2 * spin * r * sin2 / sigma
    gphiphi = (r**2 + spin**2 + 2 * spin**2 * r * sin2 / sigma) * sin2
    grr = sigma / delta

    phase = index - 40 if evolving else 0
    vr = -.015 * (1 + .05 * phase)
    omega = .4 * (1 + .04 * phase) / (r**1.5 + spin)
    ut = 1 / np.sqrt(-(gtt + 2*gtphi*omega + grr*vr**2 + gphiphi*omega**2))
    ur, uphi = ut*vr, ut*omega
    br = .005 * np.cos(phi)
    btheta = .05 / r
    bphi = .008 / r
    bt = -(grr*ur*br + (gtphi*ut + gphiphi*uphi)*bphi) / (gtt*ut + gtphi*uphi)

    rows = np.zeros((nx, ny, nz, 35), dtype="<f4")
    rows[..., :3] = np.indices((nx, ny, nz)).transpose(1, 2, 3, 0)
    rows[..., 3:9] = np.stack((x1, x2, phi, r, theta, phi), axis=-1)
    rows[..., 9] = (1 + .22*np.cos(phi) + .4*x2) * np.exp(-r / 25)
    rows[..., 10] = rows[..., 9] * .05 * (1 + .05 * phase)
    rows[..., 9] *= 1 + .13 * phase
    # Convert BL four-vectors into the MKS components stored by HARM3D.
    rows[..., 18:22] = np.stack((ut + 2*r/delta*ur, ur/r, np.zeros_like(r),
                                 uphi + spin/delta*ur), axis=-1)
    rows[..., 26:30] = np.stack((bt + 2*r/delta*br, br/r, btheta/np.pi,
                                 bphi + spin/delta*br), axis=-1)
    rows[..., 26:30] *= field_scale * (1 + .09 * phase)
    header = " ".join(str(v) for v in [20 * index, nx, ny, nz, x1[0,0,0], x2[0,0,0],
                      phi[0,0,0], x1[1,0,0]-x1[0,0,0], 1/ny, 2*np.pi/nz,
                      spin, 4/3, 0, 1, 0]) + "\n"
    (directory / "header").write_text(header)
    if formatted:
        data = np.zeros_like(rows, dtype=np.float64)
        data[..., :6] = rows[..., 3:9]
        # Physical radii and polar angles are independent columns in this layout.
        data[..., 3] *= 1.005
        data[..., 4] += .007 * np.sin(theta)
        data[..., 9:11] = rows[..., 9:11]
        data[..., 19:23] = rows[..., 18:22]
        data[..., 27:31] = rows[..., 26:30]
        with (directory / f"dump{index:03}").open("w") as handle:
            handle.write(header)
            for slab in data.reshape(nx * ny, nz, 35):
                for k, row in enumerate(slab):
                    values = ",".join(f"{v:.16e}".replace("e", "D") for v in row)
                    # Each Fortran READ consumes one entire azimuth slab.
                    handle.write(values + (",123.5" if k == nz - 1 else "") + "\n")
    else:
        (directory / f"dump{index:03}.bin").write_bytes(header.encode() + rows.tobytes())


def check_harm3d(root):
    import grtrans_python as gt
    with tempfile.TemporaryDirectory() as wd:
        directory = Path(wd)
        params = dict(fname="HARM3D", fhfile=str(directory / "header"), fdfile=str(directory / "dump"),
                      findf=40, nvals=4, ename="POLSYNCHTH", nt=1, fnt=1, standard=1,
                      spin=.9375, mumin=.6428, mumax=.6428, nmu=1, phi0=-.5, uout=.04,
                      nn=[4, 4, 90], i2=16, gridvals=[4, 14, 4, 14], iname="delo",
                      mbh=4e6, nmdot=1, mdotmin=1.57e15, mdotmax=1.57e15,
                      nfreq=1, fmin=2.3e11, gmin=1., muval=.25)
        for mode, channels in [("RHO", 1), ("POLSYNCHTH", 4), ("POLSYNCHPL", 4)]:
            write_snapshot(directory, field_scale=30 if mode == "POLSYNCHPL" else 1)
            _, image, _ = gt.run_image(**{**params, "ename": mode, "nvals": channels})
            expected = np.loadtxt(root / f"reference/fixtures/fortran/harm3d_{mode.lower()}.txt",
                                  ndmin=2)
            assert image.shape == (16, channels, 1)
            err = np.abs(image[:, :, 0] - expected).sum(axis=0) / np.abs(expected).sum(axis=0)
            assert np.all(err < 1e-5), (mode, err)
        _, cut, _ = gt.run_image(**{**params, "ename": "RHO", "nvals": 1, "sigcut": 0.0})
        np.testing.assert_array_equal(cut, 0.0)
        path = directory / "dump040.bin"
        for index in range(38, 47):
            write_snapshot(directory, index=index, evolving=True)
        for count, dt, lookback in [(1, 10, 1), (2, 20, 2), (3, 60, 1)]:
            fixture = root / f"reference/fixtures/fortran/harm3d_series_{count}_{dt}_{lookback}.txt"
            # File rows are ordered by frame then pixel. The five columns are density and I,Q,U,V.
            expected = np.loadtxt(fixture).reshape(3, 16, 5)
            for mode, channels, ref in [("RHO", 1, expected[:, :, :1]),
                                        ("POLSYNCHTH", 4, expected[:, :, 1:])]:
                settings = {**params, "nt": 3, "fnt": count, "dt": dt, "nload": lookback,
                            "ename": mode, "nvals": channels}
                _, image, _ = gt.run_image(**settings)
                assert image.shape == (16, channels, 3)
                errors = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(axis=1)
                assert np.all(errors < 1e-5), (settings, errors)
        # The oldest frame must also carry a valid, ordered time when fnt > 1.
        older = directory / "dump039.bin"
        header, payload = older.read_bytes().split(b"\n", 1)
        older.write_bytes(b"810 " + header.split(b" ", 1)[1] + b"\n" + payload)
        for overrides, message in [({"spin": .4}, "spin"), ({"nt": 3, "dt": -1.0}, "dt"),
                                   ({"fnt": 2}, "dump times"), ({"fnt": 0}, "positive fnt")]:
            try:
                gt.run_image(**{**params, **overrides})
            except ValueError as error:
                assert message in str(error)
            else:
                raise AssertionError(f"accepted invalid HARM3D input {overrides}")
        write_snapshot(directory, formatted=True)
        # When both layouts exist, a corrupt binary dump remains an error.
        path.write_bytes(path.read_bytes()[:-4])
        try:
            gt.run_image(**params)
        except ValueError as error:
            assert "35 float32" in str(error)
        else:
            raise AssertionError("accepted a truncated HARM3D snapshot")
        path.unlink()
        expected = np.loadtxt(root / "reference/fixtures/fortran/harm3d_formatted.txt")
        for mode, channels, ref in [("RHO", 1, expected[:, :1]), ("POLSYNCHTH", 4, expected[:, 1:])]:
            _, image, _ = gt.run_image(**{**params, "ename": mode, "nvals": channels})
            assert image.shape == (16, channels, 1)
            errors = np.abs(image[:, :, 0] - ref).sum(axis=0) / np.abs(ref).sum(axis=0)
            assert np.all(errors < 1e-5), (mode, errors)
        # Read three observer frames with a two-snapshot light-travel-time window.
        for index in range(39, 43):
            (directory / f"dump{index:03}.bin").unlink(missing_ok=True)
            write_snapshot(directory, index=index, evolving=True, formatted=True)
        expected = np.loadtxt(root / "reference/fixtures/fortran/harm3d_formatted_series.txt").reshape(3, 16, 5)
        for mode, channels, ref in [("RHO", 1, expected[:, :, :1]), ("POLSYNCHTH", 4, expected[:, :, 1:])]:
            _, image, _ = gt.run_image(**{**params, "nt": 3, "fnt": 2, "dt": 20, "nload": 2,
                                          "ename": mode, "nvals": channels})
            errors = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(axis=1)
            assert np.all(errors < 1e-5), (mode, errors)
        formatted = directory / "dump040"
        formatted.write_text(formatted.read_text().splitlines()[0] + "\n")
        try:
            gt.run_image(**params)
        except ValueError as error:
            assert "incomplete real record" in str(error)
        else:
            raise AssertionError("accepted an incomplete formatted HARM3D dump")
