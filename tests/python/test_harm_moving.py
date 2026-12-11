"""A HARM snapshot sequence with evolving, normalized velocity and magnetic vectors."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def write_sequence(root, work):
    with (root / "reference/fixtures/harm/dump040").open() as src:
        header = next(src).split()
        nx, ny = map(int, header[1:3])
        stride = 8
        rows = np.array(
            [
                line.split()[:34]
                for i, line in enumerate(src)
                if i // ny % stride == 0 and i % ny % stride == 0
            ],
            dtype=float,
        )
    header[1:3] = map(str, (nx // stride, ny // stride))
    for j in (5, 6):
        header[j] = str(float(header[j]) * stride)
    u, u_cov, b, b_cov = np.split(rows[:, 13:29], 4, axis=1)
    strength = np.sqrt((b * b_cov).sum(axis=1, keepdims=True))
    for index in range(38, 45):
        phase = index - 40
        # Boost the orthogonal fluid and magnetic four-vectors together in each
        # cell. This preserves u.u=-1, u.b=0 and b.b in the original MKS metric.
        rapidity = 0.12 * phase
        ch, sh = np.cosh(rapidity), np.sinh(rapidity)
        cells = rows.copy()
        cells[:, 13:17] = ch * u + sh * b / strength
        cells[:, 17:21] = ch * u_cov + sh * b_cov / strength
        cells[:, 21:25] = ch * b + sh * strength * u
        cells[:, 25:29] = ch * b_cov + sh * strength * u_cov
        for left, right, expected in (
            (13, 17, -1),
            (13, 25, 0),
            (21, 25, strength[:, 0] ** 2),
        ):
            np.testing.assert_allclose(
                (cells[:, left : left + 4] * cells[:, right : right + 4]).sum(axis=1),
                expected,
                atol=2e-13,
                rtol=2e-13,
            )
        # Columns 13 onward are the dump diagnostics used by the GRTRANS reader.
        # Update the HARM primitive magnetic field and Eulerian velocity as well.
        unew, bnew = cells[:, 13:17], cells[:, 21:25]
        cells[:, 9:12] = bnew[:, 1:] * unew[:, :1] - unew[:, 1:] * bnew[:, :1]
        # In these modified Kerr-Schild coordinates only the radial shift is nonzero.
        r, th = cells[:, 2], cells[:, 3]
        sigma = r * r + float(header[9]) ** 2 * np.cos(th) ** 2
        shift = 2 / (sigma + 2 * r)
        cells[:, 6:9] = unew[:, 1:]
        cells[:, 6] += unew[:, 0] * shift
        header[0] = str(20 * index)
        with (work / f"dump{index:03}").open("w") as out:
            print(*header, file=out)
            np.savetxt(out, cells, fmt="%.17e")


def pack_sequence(work):
    """Write a separate grid header and pack each radial column across records."""
    with (work / "dump040").open() as grid:
        header = next(grid).split()
    ny = int(header[2])
    (work / "grid.head").write_text(",".join(header[:7]) + "\n" + ",".join(header[7:]) + "\n")
    for dump in sorted(work.glob("dump[0-9][0-9][0-9]")):
        lines = dump.read_text().splitlines()
        time = lines[0].split()[0]
        with dump.open("w") as output:
            # GRTRANS reads grid metadata from fhfile. Only the clock is taken
            # from this 26-field record at the start of each snapshot.
            output.write(f"{time},12*0\n13*0\n")
            for first in range(1, len(lines), ny):
                fields = " ".join(lines[first:first + ny]).replace("e", "D").split()
                for start in range(0, len(fields), 61):
                    print(",".join(fields[start:start + 61]), file=output)


def options():
    return dict(
        fname="HARM",
        fdfile="dump",
        fhfile="dump040",
        findf=40,
        standard=1,
        spin=0.9375,
        mumin=0.6428,
        mumax=0.6428,
        nmu=1,
        phi0=-0.5,
        uout=0.04,
        nn=[4, 4, 90],
        i2=16,
        gridvals=[-13, 13, -13, 13],
        fnt=2,
        nt=3,
        dt=20,
        nload=2,
        mbh=4e6,
        mdotmin=1.57e15,
        mdotmax=1.57e15,
        ename="POLSYNCHTH",
        nvals=4,
        iname="delo",
        fmin=2.3e11,
        fmax=2.3e11,
        gmin=1,
    )


def check_moving_harm(root):
    import grtrans_python as gt

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        write_sequence(root, work)
        opts = options()
        _, image, _ = gt.run_image(
            **{**opts, "fdfile": str(work / "dump"), "fhfile": str(work / "dump040")}
        )
        ref = np.loadtxt(root / "reference/fixtures/fortran/harm_moving.txt").reshape(
            3, 16, 4
        )
        err = np.abs(image.transpose(2, 0, 1) - ref).sum(axis=1) / np.abs(ref).sum(
            axis=1
        )
        assert np.all(err < [2e-6, 7e-5, 5e-6, 2e-5]), err
        regular = {**opts, "fdfile": str(work / "dump"), "fhfile": str(work / "dump040")}
        check_harm_window(root, regular)
        _, regular_single, _ = gt.run_image(**{**regular, "nt": 1, "fnt": 1, "nload": 1})
        pack_sequence(work)
        packed = {**opts, "fdfile": str(work / "dump"), "fhfile": str(work / "grid.head")}
        _, packed_image, _ = gt.run_image(**packed)
        np.testing.assert_array_equal(packed_image, image)
        _, single, _ = gt.run_image(**{**packed, "nt": 1, "fnt": 1, "nload": 1})
        np.testing.assert_array_equal(single, regular_single)
        for broken, expected in [
            ({**packed, "fhfile": str(work / "missing.head")}, "missing.head"),
            (packed, "radial column"),
        ]:
            if expected == "radial column":
                dump = work / "dump040"
                dump.write_text(dump.read_text().rsplit("\n", 2)[0] + "\n")
            try:
                gt.run_image(**broken)
            except ValueError as error:
                assert expected in str(error), str(error)
            else:
                raise AssertionError(f"accepted invalid HARM input: {expected}")


def check_harm_window(root, opts):
    import grtrans_python as gt

    states = np.loadtxt(root / "reference/fixtures/fortran/harm_window.txt")
    cold = {}
    for case in np.unique(states[:, 0]):
        rows = states[states[:, 0] == case]
        width, dt = int(rows[0, 1]), rows[0, 2]
        args = {**opts, "fnt": width, "dt": dt}
        _, rolling, _ = gt.run_image(**{**args, "nt": len(rows)})
        for _, _, _, frame, index, _ in rows:
            key = (width, int(index))
            if key not in cold:
                _, image, _ = gt.run_image(**{**args, "nt": 1, "findf": key[1]})
                cold[key] = image[:, :, 0]
            np.testing.assert_array_equal(rolling[:, :, int(frame)], cold[key])
        # Ensure the evolving input makes a wrong frame an observable error.
        assert not np.array_equal(rolling[:, :, 0], rolling[:, :, -1])
