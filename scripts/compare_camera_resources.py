"""Compare Linux wall time and peak resident memory for GRTRANS camera decks."""
import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import tempfile
import time

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]


def compare_images(rust, fortran, expected_frames, expected_pixels, channels):
    with fits.open(rust) as a, fits.open(fortran) as b:
        if len(a) != len(b) or len(a) != expected_frames + 1:
            raise ValueError("Unexpected number of camera frames")
        np.testing.assert_array_equal(a[0].data, b[0].data)
        numerator = denominator = 0.0
        for left, right in zip(a[1:], b[1:]):
            x = left.data.astype(float)
            y = right.data.astype(float)
            if (x.shape != y.shape or x.size != expected_pixels * channels
                    or left.header["NU"] != right.header["NU"]):
                raise ValueError("Camera dimensions or frequency differ")
            numerator += np.abs(x - y).sum()
            denominator += np.abs(y).sum()
        if denominator == 0 or not np.isfinite(numerator + denominator):
            raise ValueError("Empty or nonfinite camera output")
        return numerator / denominator


# Expected output dimensions (frequencies, pixels, Stokes channels).
CAMERAS = {"thindisk": (25, 10000, 4), "sariaf": (1, 10000, 1), "harm": (1, 22500, 1)}


def measure(args, name, work):
    deck = (ROOT / "reference/fixtures" / name / "inputs.in").read_text()
    frames, pixels, channels = CAMERAS[name]
    if name == "thindisk" and args.thindisk_size != 100:
        size = args.thindisk_size
        pixels = size * size
        for old, new in [("nn=100,100,1,", f"nn={size},{size},1,"), ("i2=10000,", f"i2={pixels},")]:
            if deck.count(old) != 1:
                raise ValueError(f"Unexpected THINDISK input for {old}")
            deck = deck.replace(old, new)
    if name == "sariaf":
        if deck.count("cflag=0,") != 1:
            raise ValueError("Unexpected SARIAF output format")
        deck = deck.replace("cflag=0,", "cflag=1,")
    (work / "inputs.in").write_text(deck)
    executables = {"rust": args.rust.resolve(), "fortran": args.upstream.resolve() / "grtrans"}
    samples = {key: [] for key in executables}
    env = dict(os.environ, OMP_NUM_THREADS=str(args.workers), OMP_DYNAMIC="FALSE",
               RAYON_NUM_THREADS=str(args.workers))
    for trial in range(args.repeats + 1):
        for key in (list(executables) if trial % 2 == 0 else list(reversed(executables))):
            output = work / f"{key}.fits"
            output.unlink(missing_ok=True)
            (work / "files.in").write_text(f"&files\n ifile='inputs.in', ofile='{output.name}',\n/\n")
            start = time.perf_counter()
            subprocess.run([args.gnu_time, "-f", "%M", "-o", "rss", executables[key]],
                           cwd=work, env=env, check=True, stdout=subprocess.DEVNULL)
            elapsed = time.perf_counter() - start
            if not output.is_file():
                raise ValueError(f"{key} produced no FITS file")
            if trial:
                samples[key].append({"seconds": round(elapsed, 6),
                                     "peak_rss_kib": int((work / "rss").read_text())})
        error = compare_images(work / "rust.fits", work / "fortran.fits", frames, pixels, channels)
        if error > (1e-5 if name == "thindisk" else 1e-2):
            raise ValueError(f"{name} camera difference {error}")
    summaries = {k: {metric: statistics.median(row[metric] for row in rows)
                     for metric in ("seconds", "peak_rss_kib")} for k, rows in samples.items()}
    return {"samples": samples, "medians": summaries, "last_image_normalized_error": error}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rust", type=Path, help="release grtrans executable")
    parser.add_argument("upstream", type=Path, help="built c76cb11 checkout")
    parser.add_argument("--gnu-time", default="/usr/bin/time")
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--workers", type=int, default=1, help="OpenMP and Rayon worker count")
    parser.add_argument("--cases", nargs="+", choices=CAMERAS, default=["thindisk", "sariaf"])
    parser.add_argument("--thindisk-size", type=int, default=100, help="thin-disk pixels per side")
    args = parser.parse_args()
    if args.thindisk_size < 1:
        parser.error("--thindisk-size must be positive")
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    results = {}
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        for src, dst in [("ch24_vals.txt", "ch24_vals.txt"), ("thindisk.in.dist", "thindisk.in")]:
            (work / dst).symlink_to(args.upstream.resolve() / src)
        if "harm" in args.cases:
            for src, dst in [("dump040", "dump040"), ("harm.in.dist", "harm.in")]:
                (work / dst).symlink_to((args.upstream / src).resolve(strict=True))
        for name in args.cases:
            results[name] = measure(args, name, work)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
