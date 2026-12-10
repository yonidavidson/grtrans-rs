"""Generated HARMPI exports in the two layouts consumed by c76cb11."""

from pathlib import Path
import numpy as np


def write_harmpi(directory, index, small=False, heated=False, bl3=False):
    nx, ny, nz = 12, 16, 16
    a, slope = 0.9375, 0.32
    x, y, z = np.meshgrid(
        np.linspace(np.log(2.55), np.log(180), nx),
        -1 + (np.arange(ny) + 0.5) * 2 / ny,
        (np.arange(nz) + 0.5) * 2 * np.pi / nz,
        indexing="ij",
    )
    r = np.exp(x)
    th = np.pi / 2 * (1 + y) + (1 - slope) / 2 * np.sin(np.pi * (1 + y))
    dth = np.pi / 2 * (1 + (1 - slope) * np.cos(np.pi * (1 + y)))
    radial = x
    polar_r = np.zeros_like(x)
    if bl3:
        table = np.loadtxt(
            Path(__file__).resolve().parents[2]
            / "reference/fixtures/fortran/test_harmpi_bl3_grid.txt"
        ).reshape(nx, ny, 7)
        x, y, r, th, radial, polar_r, dth = [
            np.broadcast_to(table[:, :, q, None], z.shape) for q in range(7)
        ]
    coords = np.stack((x, y, z, r, th, z), axis=-1)
    sig = r * r + a * a * np.cos(th) ** 2
    delta = r * r - 2 * r + a * a
    sin2 = np.sin(th) ** 2
    gtt = -1 + 2 * r / sig
    gtp = -2 * a * r * sin2 / sig
    gpp = (r * r + a * a + 2 * a * a * r * sin2 / sig) * sin2
    grr = sig / delta
    phase = index - 40
    vp = 0.7 * (1 + 0.015 * phase) / (r**1.5 + a)
    vr = -0.008 * (1 + 0.1 * phase)
    ut = 1 / np.sqrt(-(gtt + 2 * gtp * vp + grr * vr**2 + gpp * vp**2))
    br, bt, bp = 0.2 * np.cos(th), 0.4 / r, 0.8 / r
    b0 = -(grr * vr * br + (gtp + gpp * vp) * bp) / (gtt + gtp * vp)

    def to_modified(t, rr, tt, pp):
        # umksh2uks is called with x1 for its radial multiplier in c76cb11.
        return np.stack(
            np.broadcast_arrays(
                t + 2 * r / delta * rr,
                rr / radial,
                (tt - polar_r * rr / radial) / dth,
                pp + a / delta * rr,
            ),
            axis=-1,
        )

    u = to_modified(ut, ut * vr, 0.0, ut * vp)
    b = to_modified(b0, br, bt, bp)
    rho = (1 + 0.3 * np.cos(z)) * np.exp(-r / 65) * (1 + 0.11 * phase)
    energy = 0.09 * rho * (1 + 0.2 * y)
    header = np.zeros(70 if (small or heated or bl3) else 46)
    header[0] = index
    header[1:7] = [nx, ny, nz] * 2
    header[10:16] = [
        x.min(),
        y.min(),
        z.min(),
        x[1, 0, 0] - x[0, 0, 0],
        2 / ny,
        2 * np.pi / nz,
    ]
    header[18:20] = [a, 4 / 3]
    header[33:37] = [r.min(), r.max(), slope, 0]
    header[37:39] = [14 if heated else 8, 0]
    if len(header) == 46:
        header[39:45] = [1, 1, 100, 4, 1, 1]
    else:
        header[39] = int(heated)
        header[44:49] = [1, 1, 100, 4, 1]
        header[60] = 1
        header[67] = int(small)
    if bl3:
        header[10] = np.log(2.55 - 0.2)
        header[36] = 0.2
        header[46:61] = [
            24,
            3,
            0.12,
            np.log(1.5),
            -0.96,
            0.25,
            0.4,
            5,
            22,
            6,
            120,
            0.8,
            0,
            2.55,
            3,
        ]
        header[62:65] = [-1.4, -1.1, 0.6]
    line = (" ".join(map(str, header)) + "\n").encode()
    (directory / "header").write_bytes(line)

    def stream(name, array):
        with (directory / name).open("wb") as out:
            out.write(line)
            array.astype("<f4").tofile(out)

    if small:
        metric = np.zeros(x.shape + (4, 4))
        metric[..., 0, 0], metric[..., 1, 1], metric[..., 2, 2], metric[..., 3, 3] = (
            gtt,
            grr,
            sig,
            gpp,
        )
        metric[..., 0, 3] = metric[..., 3, 0] = gtp
        jac = np.zeros_like(metric)
        jac[..., 0, 0] = jac[..., 3, 3] = 1
        jac[..., 0, 1], jac[..., 1, 1], jac[..., 2, 2], jac[..., 3, 1] = (
            -2 * r * radial / delta,
            radial,
            dth,
            -a * radial / delta,
        )
        jac[..., 2, 1] = polar_r
        cov = jac.swapaxes(-1, -2) @ metric @ jac
        con = np.linalg.inv(cov)
        geom = np.zeros(x.shape + (58,))
        geom[..., 3:9] = coords
        geom[..., 9:25] = cov.reshape(x.shape + (16,))
        geom[..., 25:41] = con.reshape(x.shape + (16,))
        geom[..., 41] = np.sqrt(-np.linalg.det(cov))
        geom[..., 47], geom[..., 51], geom[..., 52] = radial, polar_r, dth
        stream("gdump", geom)
        data = np.zeros(x.shape + ((17 if heated else 8),))
        data[..., 0], data[..., 1] = rho, energy
        data[..., 2:5] = (
            u[..., 1:] - u[..., 0, None] * con[..., 0, 1:] / con[..., 0, 0, None]
        )
        data[..., 5:8] = u[..., 0, None] * b[..., 1:] - b[..., 0, None] * u[..., 1:]
        if heated:
            for q in range(4):
                data[..., 10 + q] = 0.015 * (q + 1) * (1 + 0.3 * y + 0.1 * phase)
    else:
        data = np.zeros(x.shape + ((53 if heated else 42),))
        data[..., 3:9] = coords
        data[..., 9], data[..., 10] = rho, energy
        data[..., 18:22], data[..., 26:30] = u, b
        if heated:
            data[..., 17] = 0.015 * (1 + 0.3 * y + 0.1 * phase)
    stream(f"dump{index:03}", data)


# Name, small dump, electron heating, BL3, emission, gmin, frame count.
CASES = [
    ("mks_full_density", False, False, False, "RHO", 1, 1),
    ("mks_full_rhigh", False, False, False, "POLSYNCHTH", 4, 1),
    ("mks_full_werner", False, False, False, "POLSYNCHTH", 0, 1),
    ("mks_full_entropy", False, True, False, "POLSYNCHTH", -1, 1),
    ("mks_small_rhigh", True, False, False, "POLSYNCHTH", 4, 1),
    ("mks_small_entropy_b", True, True, False, "POLSYNCHTH", -2, 1),
    ("mks_small_series", True, True, False, "POLSYNCHTH", -4, 3),
    ("bl3_full_density", False, False, True, "RHO", 1, 1),
    ("bl3_full_werner", False, False, True, "POLSYNCHTH", 0, 1),
    ("bl3_small_entropy_a", True, True, True, "POLSYNCHTH", -1, 1),
    ("bl3_small_entropy_c", True, True, True, "POLSYNCHTH", -3, 1),
    ("bl3_small_series", True, True, True, "POLSYNCHTH", -4, 3),
]


def options(mode, gmin, frames):
    return dict(
        fname="HARMPI",
        fdfile="dump",
        fgfile="gdump",
        fhfile="header",
        findf=40,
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
        mdotmin=1e20,
        mdotmax=1e20,
        ename=mode,
        nvals=1 if mode == "RHO" else 4,
        gmin=gmin,
        fmin=2.3e11,
        muval=0.25,
        iname="delo",
        nt=frames,
        fnt=2 if frames > 1 else 1,
        dt=1.0,
    )


def check_harmpi(root):
    from tempfile import TemporaryDirectory
    import grtrans_python as gt

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, small, heated, bl3, mode, gmin, frames in CASES:
            for i in range(39, 43) if frames > 1 else [40]:
                write_harmpi(work, i, small, heated, bl3)
            opts = options(mode, gmin, frames)
            for key in ("fdfile", "fgfile", "fhfile"):
                opts[key] = str(work / opts[key])
            # External formatted headers may continue over records. The dump
            # keeps its original single text record before the binary payload.
            values = (work / "header").read_text().split()
            (work / "header").write_text("\n".join(",".join(values[i:i+7]) for i in range(0, len(values), 7)) + "\n")
            _, image, _ = gt.run_image(**opts)
            if frames == 1:
                _, embedded, _ = gt.run_image(**{**opts, "fhfile": str(work / "dump040")})
                np.testing.assert_array_equal(embedded, image)
            ref = np.loadtxt(
                root / "reference/fixtures/fortran" / f"harmpi_{name}.txt"
            ).reshape(frames, 16, opts["nvals"])
            err = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(
                axis=1
            )
            assert np.all(err < 5e-6), (name, err)
        (work / "gdump").write_bytes(b"header\n")
        try:
            gt.run_image(**opts)
        except ValueError as err:
            assert "expected" in str(err) and "bytes" in str(err)
        else:
            raise AssertionError("accepted a truncated HARMPI geometry file")
