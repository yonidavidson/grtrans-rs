"""Compare a rolling HARM snapshot window to the pinned Fortran executable."""
from pathlib import Path
import tempfile

import grtrans_python as gt
import numpy as np


def check_harm_time_window(root):
    # Downsample the shipped 256x256 dump. Only density and time differ
    # across snapshots, making the selected time slice observable with RHO.
    with (root / "reference/fixtures/harm/dump040").open() as src:
        header = next(src).split()
        nx, ny = map(int, header[1:3])
        rows = [line.split()[:34] for k, line in enumerate(src)
                if (k // ny) % 8 == 0 and (k % ny) % 8 == 0]
        header[1:3] = [str(nx // 8), str(ny // 8)]

    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory) / "dump"
        for frame in range(38, 45):
            header[0] = str(frame * 20)
            with Path(f"{prefix}{frame:03}").open("w") as out:
                print(*header, file=out)
                for row in rows:
                    rho = float(row[4]) * (1 + (frame - 40) * 0.2)
                    print(*row[:4], rho, *row[5:], file=out)
        params = dict(fname="HARM", fdfile=str(prefix), findf=40,
                      standard=1, spin=0.9375, mumin=0.6428, mumax=0.6428,
                      nmu=1, nn=[4, 4, 90], gridvals=[-13, 13, -13, 13],
                      nt=3, mbh=4e6, mdotmin=1.57e15, mdotmax=1.57e15,
                      ename="RHO", nvals=1, iname="delo", fmin=2.3e11, gmin=1)
        # Direct Fortran frame sums with fractional dt, overlapping windows,
        # and advances that skip more than one stored snapshot.
        for count, dt, nload, expected in [
            (1, 10, 1, [8.53161831e20, 8.53161831e20, 1.02379419e21]),
            (2, 20, 2, [7.48528748e20, 9.19608148e20, 1.09068756e21]),
            (3, 40, 1, [7.35469250e20, 1.07673399e21, 1.41799871e21]),
        ]:
            _, image, _ = gt.run_image(**params, fnt=count, dt=dt, nload=nload)
            assert image.shape == (16, 1, 3)
            np.testing.assert_allclose(image.sum(axis=0)[0], expected, rtol=2e-6)
        Path(f"{prefix}041").unlink()
        try:
            gt.run_image(**params, fnt=2, dt=20)
        except ValueError as error:
            assert "dump041" in str(error)
        else:
            raise AssertionError("missing HARM snapshot accepted")
