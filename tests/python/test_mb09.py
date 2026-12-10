"""MB09 sequential-record exports with radius varying fastest in each field."""

import struct
import numpy as np


def write_mb09(directory, index, endian="<"):
    nx, ny, nz = 14, 16, 8
    z, y, x = np.meshgrid(
        (np.arange(nz) + 0.5) / nz,
        (np.arange(ny) + 0.5) / ny,
        np.linspace(np.log(1.3481), np.log(300.0), nx),
        indexing="ij",
    )

    def record(stream, payload):
        marker = struct.pack(endian + "i", len(payload))
        stream.write(marker + payload + marker)

    with (directory / "grid").open("wb") as grid:
        record(grid, struct.pack(endian + "3i", nx, ny, nz))
        for axis in (x, y, z):
            record(grid, axis.astype(endian + "f8").tobytes())
    r = np.exp(x)
    h = 2 - np.float32(1.3).item() * (r / np.float32(2.8).item()) ** (
        -np.float32(0.3).item() * (0.5 + np.arctan((r - 80) / 20) / np.pi)
    )
    th = np.pi * y + 0.5 * (1 - h) * np.sin(2 * np.pi * y)
    a = 0.9375
    sigma = r * r + a * a * np.cos(th) ** 2
    sin2 = np.sin(th) ** 2
    gtt, gtp = -1 + 2 * r / sigma, -2 * a * r * sin2 / sigma
    grr = sigma / (r * r - 2 * r + a * a)
    gpp = (r * r + a * a + 2 * a * a * r * sin2 / sigma) * sin2
    phase = index - 40
    omega = (
        -gtp / gpp
        + 0.18 * (1 + 0.015 * phase) * np.sqrt((r * r - 2 * r + a * a) * sin2) / gpp
    )
    lapse = np.sqrt((r * r - 2 * r + a * a) * sin2 / gpp)
    vr, vt = (
        -0.03 * (1 + 0.1 * phase) * lapse / np.sqrt(grr),
        0.01 * np.cos(th) * lapse / np.sqrt(sigma),
    )
    br, bt, bp = 0.2 * np.cos(th), 0.4 / r, 0.8 / r
    b0 = -(grr * vr * br + sigma * vt * bt + (gtp + gpp * omega) * bp) / (
        gtt + gtp * omega
    )
    rho = (1 + 0.3 * np.cos(2 * np.pi * z)) * np.exp(-r / 65) * (1 + 0.11 * phase)
    fields = np.stack(
        np.broadcast_arrays(
            rho, 0.03 * rho * (1 + 0.2 * y), vr, vt, omega, b0, br, bt, bp
        )
    )
    with (directory / f"dump{index:04}.bin").open("wb") as dump:
        record(dump, struct.pack(endian + "i", fields.size))
        record(dump, fields.astype(endian + "f4").tobytes())


def split_sequential_records(source, destination, endian):
    """Re-encode each logical record with padding and chained four-byte markers."""
    with source.open("rb") as inp, destination.open("wb") as out:
        while marker := inp.read(4):
            size, = struct.unpack(endian + "i", marker)
            payload = inp.read(size) + bytes(8)
            assert inp.read(4) == marker
            # Split the header too, and cross f64 boundaries in the coordinates.
            block = 3 if size <= 12 else 1021
            for offset in range(0, len(payload), block):
                part = payload[offset : offset + block]
                n = len(part)
                lead = -n if offset + n < len(payload) else n
                out.write(struct.pack(endian + "i", lead))
                out.write(part)
                out.write(struct.pack(endian + "i", -n if offset else n))


def check_mb09(root):
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import grtrans_python as gt

    with TemporaryDirectory() as wd:
        directory = Path(wd)
        opts = dict(
            fname="MB09",
            fdfile=str(directory / "dump"),
            fgfile=str(directory / "grid"),
            findf=40,
            nload=1,
            standard=1,
            spin=0.9375,
            mumin=0.12,
            mumax=0.12,
            nmu=1,
            phi0=-0.5,
            uout=0.04,
            nn=[4, 4, 90],
            i2=16,
            gridvals=[6, 12, -1, 1],
            iname="delo",
            mbh=4e6,
            nmdot=1,
            mdotmin=1e13,
            mdotmax=1e13,
            nfreq=1,
            fmin=2.3e11,
            muval=0.25,
            gmin=4,
        )
        for endian in ("<", ">"):
            for i in range(39, 44):
                write_mb09(directory, i, endian)
            for mode, channels, frames in [
                ("RHO", 1, 1),
                ("POLSYNCHTH", 4, 1),
                ("POLSYNCHTH", 4, 3),
            ]:
                _, image, _ = gt.run_image(
                    **opts,
                    ename=mode,
                    nvals=channels,
                    nt=frames,
                    fnt=2 if frames > 1 else 1,
                    dt=3.0,
                )
                path = (
                    root
                    / "reference/fixtures/fortran"
                    / f"mb09_{mode.lower()}_{frames}.txt"
                )
                ref = np.loadtxt(path).reshape(frames, 16, channels)
                error = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(
                    ref
                ).sum(axis=1)
                assert np.all(error < 2e-6), (mode, frames, error)
            split = directory / "split_grid"
            split_sequential_records(directory / "grid", split, endian)
            density = dict(opts, ename="RHO", nvals=1)
            _, ordinary, _ = gt.run_image(**density)
            _, chained, _ = gt.run_image(**dict(density, fgfile=str(split)))
            np.testing.assert_array_equal(chained, ordinary)
            split_sequential_records(
                directory / "dump0040.bin", directory / "split_dump0040.bin", endian
            )
            _, chained_dump, _ = gt.run_image(
                **dict(density, fgfile=str(split), fdfile=str(directory / "split_dump"))
            )
            np.testing.assert_array_equal(chained_dump, ordinary)
            jet, wind = gt.mb09_jet_wind_power(
                str(directory / "grid"), str(directory / "dump"), 40, 0.9375
            )
            ref = np.loadtxt(root / "reference/fixtures/fortran/mb09_power.txt")
            np.testing.assert_allclose(
                np.column_stack((jet, wind)), ref, rtol=2e-6, atol=1e-12
            )
        # Move the entire radial grid beyond the camera. Every sample is vacuum.
        gridfile = directory / "grid"
        original = gridfile.read_bytes()
        grid = bytearray(original)
        coords = np.frombuffer(grid, dtype=">f8", offset=24, count=14 * 16 * 8)
        coords += 15.0
        gridfile.write_bytes(grid)
        _, image, _ = gt.run_image(**opts, ename="POLSYNCHTH", nvals=4)
        assert np.all(image == 0.0)
        gridfile.write_bytes(original)
        dump = directory / "dump0040.bin"
        dump.write_bytes(dump.read_bytes()[:-1])
        try:
            gt.run_image(**opts, ename="RHO", nvals=1)
        except ValueError as err:
            assert "marker" in str(err)
        else:
            raise AssertionError("accepted incomplete MB09 record")
