"""Compare mutable geokerr module buffers with the original Fortran wrapper."""

from collections import defaultdict
from pathlib import Path
import numpy as np
from geokerr import class_geokerr as geo


def _references(root):
    pixels = defaultdict(list)
    rays = defaultdict(list)
    for line in (
        (root / "reference/fixtures/fortran/geokerr_module.txt")
        .read_text()
        .splitlines()
    ):
        kind, mode, pix, step, *values = line.split()
        values = np.array(values, float)
        if kind == "P":
            pixels[int(mode)].append(values)
        else:
            rays[int(mode), int(pix) - 1].append(values)
    return pixels, rays


def check_geokerr_api(root):
    from test_geokerr_prompt import check_prompt

    check_prompt(root)
    pixels, rays = _references(root)
    for mode in (1, 2, 3):
        bounds = (
            (-9.0, 9.0, -9.0, 9.0, 100.0) if mode == 1 else (3.0, 10.0, -9.0, 9.0, 15.0)
        )
        standard = 2 if mode == 1 else 1
        geo.init_pix_data(9)
        aarr = geo.aarr
        geo.pixel(standard, *bounds, 2 if mode == 1 else 1, 3, 3, 24, 0.01, 0.5, 0.9375)
        assert aarr is geo.aarr
        actual = np.column_stack(
            [
                geo.aarr,
                geo.barr,
                geo.q2arr,
                geo.larr,
                geo.ufarr,
                geo.mufarr,
                geo.suarr,
                geo.smarr,
                geo.tpmarr,
                geo.tprarr,
                np.full(9, geo.u0),
                np.full(9, geo.offset),
            ]
        )
        np.testing.assert_allclose(actual, pixels[mode], atol=2e-12, rtol=2e-13)
        for i in (0, 4, 8):
            fill = int(mode == 2)
            points = 38 if fill else 24
            geo.init_geokerr_data(points)
            original_u = geo.u
            geo.call_geokerr(
                geo.u0,
                geo.ufarr[i],
                0.01,
                0.5,
                geo.mufarr[i],
                0.9375,
                geo.larr[i],
                geo.q2arr[i],
                geo.aarr[i],
                geo.barr[i],
                geo.tpmarr[i],
                geo.tprarr[i],
                geo.suarr[i],
                geo.smarr[i],
                24,
                geo.offset,
                int(mode != 3),
                int(mode == 1),
                fill,
                2,
                18,
            )
            assert original_u is geo.u
            ref = np.array(rays[mode, i])
            actual = np.column_stack(
                (
                    geo.u,
                    geo.mu,
                    geo.dt,
                    geo.dphi,
                    geo.lam,
                    geo.tpmi,
                    geo.tpri,
                    np.full(points, geo.ncase),
                )
            )[: len(ref)]
            cols = [0, 1, 5, 6, 7] if mode == 3 else list(range(8))
            np.testing.assert_array_equal(actual[:, 5:], ref[:, 5:])
            np.testing.assert_allclose(
                actual[:, cols], ref[:, cols], rtol=2e-12, atol=1e-11
            )
            geo.del_geokerr_data()
            assert geo.u is None
        geo.del_pix_data()
        assert geo.aarr is None


def check_upstream_driver(root):
    """Optional comparison with the untouched c76cb11 geokerr_interface on PYTHONPATH."""
    from geokerr_interface import geokerr

    _, rays = _references(root)
    for mode in (1, 2, 3):
        rect = mode == 1
        camera = geokerr()
        u, mu, t, lam, phi, tpmi, tpri, i1, i2 = camera.run_camera(
            standard=2 if rect else 1,
            n=[3, 3, 24],
            mu0=0.5,
            a=0.9375,
            uout=0.01,
            avals=[-9, 9, -9, 9] if rect else [3, 10, -9, 9],
            rcut=100 if rect else 15,
            nrotype=2 if rect else 1,
            kext=2,
            next=18,
            mufill=int(mode == 2),
            phit=int(mode != 3),
        )
        for i in (0, 4, 8):
            ref = np.array(rays[mode, i])
            actual = np.column_stack(
                [v[i, i1[i] : i2[i]] for v in (u, mu, t, phi, lam, tpmi, tpri)]
            )
            cols = [0, 1, 5, 6] if mode == 3 else list(range(7))
            np.testing.assert_allclose(
                actual[:, cols], ref[:, cols], rtol=2e-12, atol=1e-11
            )


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    check_geokerr_api(root)
    check_upstream_driver(root)
