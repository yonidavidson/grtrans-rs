# Camera runtime and peak memory

What does it cost to reproduce a camera image with the Rust port? These measurements compare the command-line executables on two of the published camera inputs. Each pair runs on the same CPU, uses one worker and writes FITS output. Building the programs and comparing the images happen outside the timed interval.

| Camera | Build | Wall time | Peak RSS |
| --- | --- | ---: | ---: |
| THINDISK | Rust | 0.071 s | 17.1 MiB |
| THINDISK | Fortran | 0.149 s | 22.7 MiB |
| SARIAF | Rust | 8.99 s | 4.5 MiB |
| SARIAF | Fortran | 10.60 s | 10.3 MiB |

On this host the median speedups were 2.11× for THINDISK and 1.18× for SARIAF. Peak process memory fell by 25% and 57%, respectively. All THINDISK output pixels matched exactly. The normalized absolute difference for SARIAF was 3.65 × 10⁻⁶.

Each entry is the median of six fresh processes, following one warm-up per executable and case. The harness alternates which executable goes first. Wall time includes startup, input, ray tracing and file output. Peak resident set size is GNU time’s maximum for the child executable, converted from KiB to MiB. It includes resident code and libraries as well as data. The native Rust FITS writer and Fortran’s CFITSIO writer are both part of the measurement. [Individual runs](camera-performance-linux.json) · [Benchmark harness](../scripts/compare_camera_resources.py)

## Inputs and machine

- **THINDISK** uses the unchanged 100 × 100 fixture with four Stokes components and 25 observing frequencies. [Input deck](../reference/fixtures/thindisk/inputs.in)
- **SARIAF** uses the 100 × 100 fixture at 230 GHz with 400 requested geodesic samples per ray and one intensity channel. The harness changes only the output format to FITS for both implementations. [Input deck](../reference/fixtures/sariaf/inputs.in)
- **Host** was an x86-64 Linux container on an AMD EPYC 9V45. Both programs and the harness were pinned to one logical CPU. Files were written to the same temporary filesystem with warm caches.
- **Builds** used Rust 1.100.0 with the default Cargo release profile and GNU Fortran 14.2 with the upstream GNU release flags (`-O3 -fopenmp -fPIC`). Rust was built from the code merged at `b97ebe8`. The Fortran source was `c76cb11` with the repository’s namelist declaration-order compatibility patch. [Fortran patch](../reference/upstream/gfortran15.patch)

The harness reads both outputs after every pair. It checks the camera coordinates, frame count, frequencies and sample count, then sums absolute pixel differences over all frames and divides by the sum of absolute Fortran pixel values. These cases cover analytic models on one core. Multi-core scaling, production snapshot memory and performance on other machines are open measurements.

## Repeat the comparison on Linux

Install a Rust toolchain, GNU Fortran, Make, pkg-config, the CFITSIO development library, GNU time, and Python with NumPy and Astropy. From the Rust repository, build both executables:

```sh
cargo build --release --locked -p grtrans
upstream=$(mktemp -d)
git clone https://github.com/jadexter/grtrans.git "$upstream"
git -C "$upstream" checkout c76cb11fa1396516f38ba6f972c68fbb5b5ae984
git -C "$upstream" apply "$PWD/reference/upstream/gfortran15.patch"
sed -e "s|/path/to/grtrans|$upstream|" -e "s|/path/to/cfitsio|$(pkg-config --variable=libdir cfitsio)|" \
  "$upstream/Makefile.top.sample" > "$upstream/Makefile.top"
make -C "$upstream" FFLAGS='-std=legacy -fallow-argument-mismatch' grtrans
```

Choose a CPU allowed by `taskset -pc $$`. This run used CPU 1. The script sets the Rayon and OpenMP worker counts for both programs.

```sh
taskset -c 1 python3 scripts/compare_camera_resources.py \
  target/release/grtrans "$upstream" > camera-run.json
```
