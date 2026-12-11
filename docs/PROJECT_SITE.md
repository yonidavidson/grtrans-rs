# Project site

The site is a static camera explorer and benchmark index. Serve the repository's `site` directory and open the printed address. No build step or external service is needed to explore the images.

```sh
python3 -m http.server 8000 --directory site
```

## Camera and photon paths

The camera uses the THINDISK student lab input with dimensionless spin 0.9, a 384×384 screen spanning 42 gravitational radii, and three logarithmically spaced frequencies from 2.41×10¹⁶ to 3.856×10¹⁷ Hz. Its three viewing cosines are 0.8, 0.5 and 0.26. The angle labels round to the nearest degree. Pixels are sorted using the camera coordinates stored in FITS. The screen crops the top and bottom of the square image for display and labels the horizontal scale in GM/c².

Total intensity uses a linear color scale normalized to the brightest pixel across all inclinations at the selected frequency. The linear polarization fraction uses √(Q² + U²) / I for positive I. Zero-intensity pixels are black. The percentage scale is shared across all frequencies and inclinations. The peak readout uses the full square image.

The photon paths come from the Rust `geodesic_ray` interface. The 25 rays have horizontal impact parameters from −12 to 12, vertical impact parameter 0.02, viewing cosine 0.01, spin 0.9 and outer inverse radius 0.035. The plot projects Boyer–Lindquist coordinates onto the equatorial plane. The warm lines reach within 0.015 gravitational radii of the horizon. The other rays turn outward.

To regenerate the images, build the binary and install the Python bindings and rendering libraries in the same virtual environment.

```sh
cargo build --release --locked -p grtrans
python3 -m venv /tmp/grtrans-site-venv
. /tmp/grtrans-site-venv/bin/activate
python -m pip install maturin numpy astropy matplotlib pillow
maturin develop --release --locked -m crates/grtrans-python/Cargo.toml
python scripts/render_site_camera.py target/release/grtrans
```

To repeat the comparison of all nine camera frames, add `--upstream-build /path/to/upstream` to the rendering command. Use a built checkout of GRTRANS at `c76cb11` containing `grtrans`, `ch24_vals.txt` and `thindisk.in.dist`. The script compares every stored Stokes component before color mapping and writes per-frame results to [camera-reference.json](../site/assets/camera-reference.json). On x86-64 Linux, 5,308,415 of 5,308,416 components matched exactly. The largest per-frame normalized absolute difference was 2.69×10⁻¹⁵ when rounded upward.

## Benchmarks and publication

The eight rows link to the executable Rust regressions behind the README's camera validation table. Update the site after changing a case or measured error.

```sh
python scripts/sync_site_benchmarks.py
python scripts/sync_site_benchmarks.py --check
```

To publish, select **GitHub Actions** under the repository's **Settings → Pages** and run **Publish project site** on the default branch. The workflow checks the benchmark rows and deploys the contents of `site/`.
