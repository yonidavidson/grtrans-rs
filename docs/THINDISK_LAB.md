# A first polarized image with GRTRANS in Rust

How does viewing angle change the apparent shape of a thin accretion disk? Start by reproducing a reference image. Then change only the viewing angle and compare the same frequency in both runs.

## Reproduce the reference

On Linux or macOS, start with Git and a stable Rust toolchain. The first build needs internet access to download dependencies. This exercise uses a public revision and the input data bundled with it.

```sh
git clone https://github.com/yonidavidson/grtrans-rs.git
cd grtrans-rs
git checkout --detach 984826f4144b219a76a677bdd5d94e616b42caa9
cargo test --locked --release -p grtrans --test fits_output -- --nocapture
```

Look for two passing tests and the line giving the THINDISK relative error. The test sums absolute differences between Rust and Fortran over 10,000 pixels, four Stokes components, and 25 frequencies, then divides by the sum of the absolute Fortran values. A Linux run gave 1.14 × 10⁻⁷. The FITS test requires a value below 10⁻⁴. This comparison checks numerical agreement for this particular disk model.

## Change the viewing angle

Run the following from the repository root. Each directory gets its own input deck and FITS file. Keeping them together lets someone reproduce either result.

```sh
cargo build --locked --release -p grtrans
bin="$PWD/target/release/grtrans"
lab=$(mktemp -d)
for view in reference face_onward; do
  mkdir "$lab/$view"
  cp reference/fixtures/thindisk/inputs.in "$lab/$view/inputs.in"
  printf "&files\n ifile='inputs.in',\n ofile='disk.fits',\n/\n" > "$lab/$view/files.in"
done
sed 's/mumin=0.26/mumin=0.8/; s/mumax=0.26/mumax=0.8/' \
  "$lab/reference/inputs.in" > "$lab/face_onward/inputs.in"
for view in reference face_onward; do
  (cd "$lab/$view" && "$bin")
done
printf 'Results in %s\n' "$lab"
```

The angle is measured from the disk axis. Its cosine changes from 0.26 to 0.8, corresponding to about 75° and 37°. Keep spin, frequency, and color scale fixed when comparing the images.

## Plot the two images

Use the same shell so that `$lab` still points to your results. This step needs Python 3 with Astropy and Matplotlib. To install them in an isolated environment, run:

```sh
python3 -m venv "$lab/venv"
. "$lab/venv/bin/activate"
python -m pip install astropy matplotlib
```

The primary FITS array gives each pixel’s camera coordinates. Each extension contains the four Stokes components at one frequency. The script plots total intensity (Stokes I) from the first extension, using the same frequency, field of view, and color scale for both panels.

```sh
python - "$lab" <<'PY'
from pathlib import Path
import sys

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

lab = Path(sys.argv[1])
images = []
frequencies = []
for name in ("reference", "face_onward"):
    with fits.open(lab / name / "disk.fits") as hdus:
        alpha, beta = hdus[0].data.reshape(-1, 2).T
        hdu = hdus[1]
        nx, ny = int(hdu.header["NX"]), int(hdu.header["NY"])
        intensity = hdu.data.reshape(-1, 4)[:, 0]
        order = np.lexsort((alpha, beta))
        images.append(intensity[order].reshape(ny, nx))
        frequencies.append(hdu.header["NU"])
        print(f"{name}: peak Stokes I = {intensity.max():.2f}")

assert frequencies[0] == frequencies[1], "Select the same frequency in both files"
fig, axes = plt.subplots(1, 2, figsize=(8, 4), layout="constrained")
peak = max(image.max() for image in images)
for ax, image, label in zip(axes, images, ("75°", "37°")):
    im = ax.imshow(image, origin="lower", extent=(-21, 21, -21, 21),
                   cmap="inferno", vmin=0, vmax=peak)
    ax.set(title=label, xlabel="Camera α (gravitational radii)")
axes[0].set_ylabel("Camera β (gravitational radii)")
fig.colorbar(im, ax=axes, label="Stokes I")
fig.suptitle(f"Thin disk at {frequencies[0]:.3g} Hz")
fig.savefig(lab / "thin-disk.png", dpi=160)
print(lab / "thin-disk.png")
PY
```

Open the printed PNG path. In the tested run at 2.41 × 10¹⁶ Hz, the peak intensities were about 165.11 and 133.77. For your lab report, describe how the apparent shape and bright side of the disk change. Record the solver revision, both inclinations, the frequency and the reference error. If any step was unclear, [tell us where you first had to guess](https://github.com/yonidavidson/grtrans-rs/issues/2).

The original Fortran code and numerical methods are by Jason Dexter and collaborators. Credit the original work when using this exercise. [Dexter (2016)](https://doi.org/10.1093/mnras/stw1526) · [Dexter & Agol (2009)](https://doi.org/10.1088/0004-637X/696/2/1616) · [Original GRTRANS repository](https://github.com/jadexter/grtrans)
