"""Run a generated simulation snapshot through the upstream namelist entry point."""

import os
from pathlib import Path
import re
import subprocess
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[2]


def write_camera(executable, work, options, output):
    deck = (ROOT / "reference/fixtures/harm/inputs.in").read_text()
    for key, value in {**options, "cflag": 1}.items():
        if isinstance(value, str):
            value = repr(value)
        if isinstance(value, list):
            value = ",".join(map(str, value))
        deck, count = re.subn(rf"(?m)^ {key}=.*,$", f" {key}={value},", deck)
        if count != 1:
            raise ValueError(f"expected one assignment for {key}")
    (work / "files.in").write_text("&files\n ifile='inputs.in',ofile='out.fits',\n/\n")
    (work / "inputs.in").write_text(deck)
    (work / "out.fits").unlink(missing_ok=True)
    subprocess.run(
        [executable.resolve()],
        cwd=work,
        env={**os.environ, "OMP_NUM_THREADS": "1"},
        check=True,
    )
    with fits.open(work / "out.fits") as hdus:
        npix = options["nn"][0] * options["nn"][1]
        images = np.concatenate(
            [h.data.reshape(npix, options["nvals"]) for h in hdus[1:]]
        )
    np.savetxt(output, images, fmt="%.9e")
