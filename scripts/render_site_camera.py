"""Render the website's THINDISK camera with the Rust executable and a shared intensity scale."""
import argparse
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import matplotlib
import numpy as np
from astropy.io import fits
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
SIZE = 384
VIEWS = [("37", 0.8), ("60", 0.5), ("75", 0.26)]


def replace_value(deck, name, value):
    updated, count = re.subn(rf"(?m)^(\s*{name}=)[^\n]*", lambda m: f"{m[1]}{value},", deck)
    if count != 1:
        raise ValueError(f"Expected one {name} in the THINDISK deck")
    return updated


def compare_camera(work, upstream, view):
    """Compare full-precision reads of the two executables' single-precision FITS arrays."""
    for name, source in [("ch24_vals.txt", "ch24_vals.txt"), ("thindisk.in", "thindisk.in.dist")]:
        if not (work / name).exists():
            (work / name).symlink_to(upstream / source)
    (work / "files.in").write_text("&files\n ifile='inputs.in',\n ofile='native.fits',\n/\n")
    subprocess.run([upstream / "grtrans"], cwd=work, check=True, stdout=subprocess.DEVNULL,
                   env={**os.environ, "OMP_NUM_THREADS": "1"})
    comparisons = []
    with fits.open(work / "disk.fits") as rust, fits.open(work / "native.fits") as native:
        if len(rust) != len(native) or not np.array_equal(rust[0].data, native[0].data):
            raise ValueError("Fortran and Rust camera grids differ")
        for a, b in zip(rust[1:], native[1:]):
            if a.header["NU"] != b.header["NU"] or a.data.shape != b.data.shape:
                raise ValueError("Fortran and Rust frame layouts differ")
            x, y = a.data.astype(np.float64), b.data.astype(np.float64)
            comparisons.append({
                "inclination_degrees": int(view), "frequency_hz": float(a.header["NU"]),
                "stokes_samples": int(x.size), "exact_samples": int(np.count_nonzero(x == y)),
                "normalized_absolute_error": float(np.abs(x - y).sum() / np.abs(y).sum()),
            })
    (work / "native.fits").unlink()
    return comparisons


def render(binary, dest, upstream=None):
    dest.mkdir(parents=True, exist_ok=True)
    template = (ROOT / "reference/fixtures/thindisk/inputs.in").read_text()
    planes = {}
    polarization = {}
    frequencies = None
    comparisons = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for view, cosine in VIEWS:
            (work / "files.in").write_text("&files\n ifile='inputs.in',\n ofile='disk.fits',\n/\n")
            deck = template
            for name, value in {
                "mumin": cosine, "mumax": cosine, "nn": f"{SIZE},{SIZE},1",
                "i2": SIZE * SIZE, "nfreq": 3, "fmax": "3.856e17",
            }.items():
                deck = replace_value(deck, name, value)
            (work / "inputs.in").write_text(deck)
            subprocess.run([binary], cwd=work, check=True)
            with fits.open(work / "disk.fits") as hdus:
                alpha, beta = hdus[0].data.reshape(-1, 2).T
                order = np.lexsort((alpha, beta))
                hz = [float(h.header["NU"]) for h in hdus[1:]]
                if frequencies is not None and hz != frequencies:
                    raise ValueError("Frequency mismatch across inclinations")
                frequencies = hz
                for band, hdu in enumerate(hdus[1:]):
                    stokes = np.flip(hdu.data.reshape(-1, 4)[order].reshape(SIZE, SIZE, 4), axis=0)
                    intensity, q, u = np.moveaxis(stokes[:, :, :3].astype(np.float64), -1, 0)
                    planes[view, band] = intensity
                    polarization[view, band] = np.divide(
                        np.hypot(q, u), intensity, out=np.zeros_like(intensity), where=intensity > 0
                    )
            if upstream:
                comparisons.extend(compare_camera(work, upstream, view))
            (work / "disk.fits").unlink()
    if comparisons:
        (dest / "camera-reference.json").write_text(json.dumps(comparisons, indent=2) + "\n")
    peaks = {view: [] for view, _ in VIEWS}
    fraction_peaks = {view: [] for view, _ in VIEWS}
    scale_percent = int(np.ceil(max(float(p.max()) for p in polarization.values()) * 100))
    for band in range(len(frequencies)):
        high = max(float(planes[v, band].max()) for v, _ in VIEWS)
        for view, _ in VIEWS:
            pixels = planes[view, band]
            image = matplotlib.colormaps["inferno"](np.clip(pixels / high, 0, 1), bytes=True)
            Image.fromarray(image[:, :, :3]).save(dest / f"disk-{view}-{band}.png", optimize=True)
            peaks[view].append(float(pixels.max()))
            fraction = polarization[view, band]
            colors = matplotlib.colormaps["cividis"](np.clip(fraction * 100 / scale_percent, 0, 1), bytes=True)
            colors[pixels <= 0, :3] = 0
            Image.fromarray(colors[:, :, :3]).save(dest / f"pol-{view}-{band}.png", optimize=True)
            fraction_peaks[view].append(float(fraction.max() * 100))
    (dest / "camera.json").write_text(json.dumps({
        "frequencies": frequencies, "peaks": peaks,
        "cosines": dict(VIEWS), "size": SIZE,
        "fractionPeaks": fraction_peaks, "fractionScale": scale_percent,
    }, indent=2) + "\n")


def render_rays(dest):
    from grtrans_python import geodesic_ray
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Circle

    fig = Figure(figsize=(7.2, 4.0), dpi=120, facecolor="#0d151b")
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], aspect="equal", facecolor="#0d151b")
    ax.set(xlim=(-18, 18), ylim=(-10, 10))
    ax.axis("off")
    for radius in (5, 10, 15):
        ax.add_patch(Circle((0, 0), radius, fill=False, edgecolor="#33434a",
                            linewidth=0.6, linestyle=(0, (2, 5))))
    for alpha in np.linspace(-12, 12, 25):
        x, _, _ = geodesic_ray(float(alpha), 0.02, 0.01, 0.9, 1, 0.035, 400)
        r, theta, phi = x[:, 1:].T
        projected = r * np.sin(theta)
        # Rotate the equatorial projection by 90 degrees to place the observer to the right.
        ax.plot(-projected * np.sin(phi), projected * np.cos(phi),
                color="#edaf73" if r.min() < 1.45 else "#90b1b9",
                linewidth=0.85, alpha=0.85, solid_capstyle="round")
    ax.add_patch(Circle((0, 0), 1 + np.sqrt(1 - 0.9**2), facecolor="#05090d",
                        edgecolor="#f0d4a3", linewidth=0.85, zorder=5))
    fig.savefig(dest / "kerr-rays.png", facecolor=fig.get_facecolor())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT / "site/assets")
    parser.add_argument("--upstream-build", type=Path, help="also compare each frame against this built Fortran tree")
    args = parser.parse_args()
    render(args.binary.resolve(), args.out, args.upstream_build.resolve() if args.upstream_build else None)
    render_rays(args.out)
