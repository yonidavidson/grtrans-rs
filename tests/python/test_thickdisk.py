"""Generated THICKDISK field-line dumps in the c76cb11 binary layouts."""

import re
import struct
import numpy as np


def polar(y, r):
    slope = float(np.float32(0.3)) + r / 20
    outer = 0.5 * np.pi * (1 + np.arctan(slope * (y - 0.5)) / np.arctan(slope * 0.5))
    h = 2 - float(np.float32(1.3)) * (r / float(np.float32(2.8))) ** (
        -(0.5 + np.arctan(r / 15 - 40 / 15) / np.pi)
    )
    inner = np.pi * y + (1 - h) / 2 * np.sin(2 * np.pi * y)
    w = np.arctan((r - 40) / 20) / np.pi
    pol = 2 * y - 1
    frac = float(np.float32(0.15))
    mid = np.pi / 2 * (frac * pol + (1 - frac) * pol**5 + 1)
    return mid + (0.5 + np.arctan((r - 5) / 2) / np.pi) * (
        inner * (0.5 - w) + outer * (0.5 + w) - mid
    )


def write_thickdisk(work, index):
    nx, ny, nz = 14, 16, 8
    z, y, x = np.meshgrid(
        (np.arange(nz) + 0.5) / nz,
        (np.arange(ny) + 0.5) / ny,
        np.linspace(np.log(1.349), np.log(180.0), nx),
        indexing="ij",
    )
    r = np.exp(x)
    th = polar(y, r)
    a = 0.9375

    def header(cols):
        h = [
            2 * index,
            nx,
            ny,
            nz,
            x.min(),
            y.min(),
            z.min(),
            x[0, 0, 1] - x[0, 0, 0],
            1 / ny,
            1 / nz,
            0,
            4 / 3,
            a,
            0,
            r.min(),
            r.max(),
            0.3,
            2,
            1401,
            1,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            0,
            cols,
        ]
        return (" ".join(map(str, h)) + "\n").encode()

    with (work / "grid").open("wb") as out:
        out.write(header(53))
        geom = np.zeros(x.shape + (53,), dtype="<f8")
        geom[..., 3:9] = np.stack((x, y, z, r, th, 2 * np.pi * z), axis=-1)
        geom.tofile(out)
    with (work / "thickdisk7grid.bin").open("wb") as out:
        for payload in [
            struct.pack("<3i", nx, ny, nz),
            *(v.astype("<f8").tobytes() for v in (x, y, z)),
        ]:
            mark = struct.pack("<i", len(payload))
            out.write(mark + payload + mark)
    phase = index - 40
    sigma = r * r + a * a * np.cos(th) ** 2
    delta = r * r - 2 * r + a * a
    sin2 = np.sin(th) ** 2
    gtt, gtp = -1 + 2 * r / sigma, -2 * a * r * sin2 / sigma
    grr = sigma / delta
    gpp = (r * r + a * a + 2 * a * a * r * sin2 / sigma) * sin2
    lapse = np.sqrt(delta * sin2 / gpp)
    omega = -gtp / gpp + 0.18 * (1 + 0.015 * phase) * np.sqrt(delta * sin2) / gpp
    vr = 0.045 * np.cos(2 * np.pi * y) * (1 + 0.1 * phase) * lapse / np.sqrt(grr)
    vt = 0.01 * np.cos(th) * lapse / np.sqrt(sigma)
    ut = 1 / np.sqrt(
        -(gtt + 2 * gtp * omega + grr * vr * vr + sigma * vt * vt + gpp * omega * omega)
    )
    dthdr = (polar(y, r * (1 + 5e-5)) - polar(y, r * (1 - 5e-5))) / (1e-4 * r)
    dthdy = (polar(y * (1 + 5e-7), r) - polar(y * (1 - 5e-7), r)) / (1e-6 * y)

    def modified(t, rr, tt, pp):
        return np.stack(
            (
                t + 2 * r * rr / delta,
                rr / r,
                (tt - dthdr * rr) / dthdy,
                (pp + a * rr / delta) / (2 * np.pi),
            ),
            axis=-1,
        )

    u = modified(ut, ut * vr, ut * vt, ut * omega)
    br, bt, bp = 0.2 * np.cos(th), 0.4 / r, 0.8 / r
    b0 = -(grr * vr * br + sigma * vt * bt + (gtp + gpp * omega) * bp) / (
        gtt + gtp * omega
    )
    b = (
        modified(b0, br, bt, bp)
        * (1 + 0.15 * phase)
        * np.where((r < 40) & (np.abs(y - 0.5) < 0.3), 4.0, 1.0)[..., None]
    )
    rho = (1 + 0.3 * np.cos(2 * np.pi * z)) * np.exp(-r / 65) * (1 + 0.1 * phase)
    data = np.zeros(x.shape + (11,), dtype="<f4")
    data[..., 0] = rho
    data[..., 1] = rho * (0.09 * (1 + 0.2 * y) + 0.5 * np.cos(np.pi * y) ** 12)
    data[..., 4] = u[..., 0]
    data[..., 5:8] = u[..., 1:] / u[..., 0, None]
    data[..., 8:11] = b[..., 1:] * u[..., 0, None] - u[..., 1:] * b[..., 0, None]
    with (work / f"dump{index:04}.bin").open("wb") as out:
        out.write(header(11))
        data.tofile(out)


def write_formatted(source, dest, dtype):
    """Express the same grid or field-line cells as Fortran list-directed rows."""
    header, body = source.read_bytes().split(b"\n", 1)
    columns = int(header.split()[-1])
    rows = np.frombuffer(body, dtype=dtype).reshape(-1, columns)
    with dest.open("w") as out:
        out.write(header.decode() + "\n")
        for row in rows:
            words = ",".join(
                "0" if v == 0 else f"{v:.17E}".replace("E", "D") for v in row
            )
            words = re.sub(
                r"(?<![^,])0(?:,0)+(?=,|$)", lambda m: f"{1 + m[0].count(',')}*0", words
            )
            out.write(words + "\n")


CASES = [
    ("grid_density", "grid", "RHO", 1, 1),
    ("grid_thermal", "grid", "POLSYNCHTH", 0, 1),
    ("mb09_thermal", "thickdisk7grid.bin", "POLSYNCHTH", 1, 1),
    ("grid_powerlaw", "grid", "POLSYNCHPL", 0, 1),
    ("mb09_series", "thickdisk7grid.bin", "POLSYNCHTH", 1, 3),
]


def options(grid, mode, jonfix, frames):
    return dict(
        fname="THICKDISK",
        fdfile="dump",
        fgfile=grid,
        findf=40,
        fjonfix=jonfix,
        standard=1,
        spin=0.9375,
        nmu=1,
        phi0=-0.5,
        uout=0.04,
        i2=16,
        nn=[4, 4, 90],
        gridvals=[6, 12, -1, 1],
        mumin=0.12,
        mumax=0.12,
        nload=1,
        mbh=4e6,
        mdotmin=1e13,
        mdotmax=1e13,
        ename=mode,
        nvals=1 if mode == "RHO" else 4,
        gmin=4,
        fmin=2.3e11,
        muval=0.25,
        iname="formal" if mode == "POLSYNCHPL" else "delo",
        nt=frames,
        fnt=2 if frames > 1 else 1,
        dt=3.0,
        jetalpha=0.02,
        p1=3.5,
        p2=3.5,
    )


def check_thickdisk(root):
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import grtrans_python as gt

    refs = root / "reference/fixtures/fortran"
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for i in range(39, 44):
            write_thickdisk(work, i)
        for name, grid, mode, jonfix, frames in CASES:
            opts = options(grid, mode, jonfix, frames)
            opts.update(fdfile=str(work / "dump"), fgfile=str(work / grid))
            _, out, _ = gt.run_image(**opts)
            ref = np.loadtxt(refs / f"thickdisk_{name}.txt").reshape(
                frames, 16, opts["nvals"]
            )
            error = np.abs(out.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(
                axis=1
            )
            assert np.all(error < (1e-4 if mode == "POLSYNCHPL" else 1e-5)), (
                name,
                error,
            )
            if name == "mb09_thermal":
                from test_mb09 import split_sequential_records

                split = work / "split_grid"
                split_sequential_records(work / grid, split, "<")
                _, chained, _ = gt.run_image(**dict(opts, fgfile=str(split)))
                np.testing.assert_array_equal(chained, out)
        for magnetic in (0, 1):
            actual = gt.thickdisk_diagnostics(
                str(work / "grid"),
                str(work / "dump"),
                40,
                0.9375,
                jonfix=False,
                magnetic=bool(magnetic),
            )
            lines = (
                (refs / f"thickdisk_profiles_{magnetic}.txt").read_text().splitlines()
            )
            assert set(actual) == set(lines[::2])
            for key, raw in zip(lines[::2], lines[1::2]):
                expected = np.array(raw.split(), float)
                assert actual[key].shape == ((14,) if expected.size == 14 else (14, 16))
                val = actual[key].ravel()
                assert np.array_equal(np.isnan(expected), np.isnan(val))
                valid = np.isfinite(expected)
                diff = np.abs(val[valid] - expected[valid]).sum()
                assert diff <= 2e-6 * np.abs(expected[valid]).sum() + 1e-20, (key, diff)
        write_formatted(work / "grid", work / "textgrid", "<f8")
        for i in range(39, 44):
            write_formatted(work / f"dump{i:04}.bin", work / f"text{i:04}.bin", "<f4")
        opts = options("grid", "POLSYNCHTH", 1, 3)
        opts.update(fgfile=str(work / "grid"), fdfile=str(work / "dump"))
        reference = gt.run_image(**opts)[1]
        for grid, prefix in [
            ("textgrid", "text"),
            ("grid", "text"),
            ("textgrid", "dump"),
        ]:
            out = gt.run_image(
                **{**opts, "fgfile": str(work / grid), "fdfile": str(work / prefix)}
            )[1]
            np.testing.assert_array_equal(out, reference)
        # Wrap each binary file's formatted header onto a second record.
        # The following bytes must still begin at the first grid or fluid cell.
        for src in [work / "grid", *sorted(work.glob("dump*.bin"))]:
            first, body = src.read_bytes().split(b"\n", 1)
            fields = first.split()
            wrapped = b",".join(fields[:10]) + b"\r\n" + b",".join(fields[10:])
            (work / ("wrapped" + src.name)).write_bytes(wrapped + b"\r\n" + body)
        wrapped_image = gt.run_image(
            **{**opts, "fgfile": str(work / "wrappedgrid"), "fdfile": str(work / "wrappeddump")}
        )[1]
        np.testing.assert_array_equal(wrapped_image, reference)

        raw = (work / "text0040.bin").read_bytes()
        for bad in [raw[: raw.rfind(b"\n", 0, -1)], raw + b"1\n", raw + b"0*1\n"]:
            (work / "text0040.bin").write_bytes(bad)
            try:
                gt.run_image(**{**opts, "fdfile": str(work / "text")})
            except ValueError as error:
                assert "formatted" in str(error)
            else:
                raise AssertionError("accepted a malformed formatted field-line file")
        (work / "dump0040.bin").write_bytes((work / "dump0040.bin").read_bytes()[:-4])
        try:
            gt.run_image(**opts)
        except ValueError as err:
            assert "bytes" in str(err)
        else:
            raise AssertionError("accepted a truncated THICKDISK dump")
