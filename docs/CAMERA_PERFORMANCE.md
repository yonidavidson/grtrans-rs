# Camera runtime and peak memory

What does it cost to reproduce a camera image with the Rust port? These measurements compare the Rust and Fortran command-line executables on analytic cameras and a camera that reads a GRMHD simulation dump. Each pair uses the same CPU allocation and writes FITS output. Building the programs and comparing the images happen outside the timed interval.

| Camera | Build | Wall time | Peak RSS |
| --- | --- | ---: | ---: |
| THINDISK | Rust | 0.071 s | 17.1 MiB |
| THINDISK | Fortran | 0.149 s | 22.7 MiB |
| SARIAF | Rust | 8.99 s | 4.5 MiB |
| SARIAF | Fortran | 10.60 s | 10.3 MiB |

On this host the median speedups were 2.11× for THINDISK and 1.18× for SARIAF. Peak process memory fell by 25% and 57%, respectively. All THINDISK output pixels matched exactly. The normalized absolute difference for SARIAF was 3.65 × 10⁻⁶.

Each entry in the table above is the median of six fresh processes, following one warm-up per executable and case. The harness alternates which executable goes first. Wall time includes startup, input, ray tracing and file output. Peak resident set size is GNU time’s maximum for the child executable, converted from KiB to MiB. It includes resident code and libraries as well as data. The native Rust FITS writer and Fortran’s CFITSIO writer are both part of the measurement. [Individual runs](camera-performance-linux.json) · [Benchmark harness](../scripts/compare_camera_resources.py)

## Worker count, snapshot I/O and resolution

| Camera | Workers | Rust time | Fortran time | Rust peak RSS | Fortran peak RSS | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| THINDISK | 1 | 0.071 s | 0.149 s | 17.1 MiB | 22.7 MiB | 2.11× |
| THINDISK | 2 | 0.040 s | 0.087 s | 17.0 MiB | 22.5 MiB | 2.17× |
| SARIAF | 1 | 8.99 s | 10.60 s | 4.5 MiB | 10.3 MiB | 1.18× |
| SARIAF | 2 | 4.81 s | 9.50 s | 5.0 MiB | 10.7 MiB | 1.98× |
| HARM | 1 | 22.88 s | 26.83 s | 9.8 MiB | 41.9 MiB | 1.17× |
| HARM | 2 | 11.97 s | 13.85 s | 10.3 MiB | 41.8 MiB | 1.16× |

On this host, one to two workers sped up SARIAF by 1.87× in Rust and 1.12× in Fortran. HARM scaled comparably in the two implementations (1.91× Rust, 1.94× Fortran). HARM’s normalized image difference was 6.09 × 10⁻⁴ with either worker count. A direct timing comparison cannot isolate which code path caused a difference.

The HARM case uses the full 150 × 150 reference deck with 400 requested samples per ray and one Stokes I channel. Each fresh process reads the 256 × 256 formatted `dump040` shipped with upstream. Its 62,456,375 bytes have SHA-256 `6692c37270a7c6f98fc4f21b6e137583f15d7815bd0aaa81e33e832ff8ba9c80`. The timing includes loading and parsing the snapshot, tracing all 22,500 rays and writing FITS. File data were warm in the OS cache. This measures one distributed snapshot and its particular file layout. [HARM deck](../reference/fixtures/harm/inputs.in) · [Upstream snapshot](https://github.com/jadexter/grtrans/blob/c76cb11/dump040)

The resolution sweep keeps the viewing geometry, four Stokes channels and 25 frequencies fixed. Only the two screen dimensions and final pixel index change.

| THINDISK pixels | Rust time | Fortran time | Rust peak RSS | Fortran peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 50 × 50 | 0.019 s | 0.044 s | 6.1 MiB | 11.8 MiB |
| 100 × 100 | 0.071 s | 0.149 s | 17.1 MiB | 22.7 MiB |
| 150 × 150 | 0.164 s | 0.321 s | 35.0 MiB | 38.9 MiB |

Each new configuration has one untimed warm-up for each executable and four timed runs per executable, with alternating run order. One-worker runs were pinned to CPU 1, two-worker runs to CPUs 1 and 2. The container had a two-CPU quota. The worker count sets Rayon in Rust and OpenMP in Fortran. The previously published one-worker THINDISK and SARIAF medians above use six runs. Time and peak RSS are full-process measures. Speedup is Fortran time divided by Rust time at the same worker count. [Individual samples and image differences](camera-scaling-linux.json)

## Compute cost

For a CPU-hour rate in USD, the estimated compute charge is `runs × seconds per run × allocated workers × rate / 3600`. The estimator on the project site uses the unrounded median wall times. Its default rate of $0.10 is illustrative. This experiment measured elapsed time and resident memory. It did not measure cloud invoices, electricity or billing minimums. On a dedicated workstation, the dollar cost of the allocation can stay fixed when a run finishes sooner. Lower memory use would reduce a cloud bill only if it allows a cheaper allocation or improves utilization.

For 1,000 HARM runs at an illustrative $0.10 per allocated core-hour, Rust uses 6.36 core-hours ($0.64) with one worker and 6.65 ($0.67) with two. Fortran uses 7.45 ($0.75) and 7.69 ($0.77), respectively. For Rust, two workers nearly halve the wait for one image, from 22.88 to 11.97 seconds, while slightly increasing the estimated compute charge. [Try another rate or batch size](https://yonidavidson.github.io/grtrans-rs/#batch-cost)

## Inputs and machine

- **THINDISK** uses the unchanged 100 × 100 fixture with four Stokes components and 25 observing frequencies. [Input deck](../reference/fixtures/thindisk/inputs.in)
- **SARIAF** uses the 100 × 100 fixture at 230 GHz with 400 requested geodesic samples per ray and one intensity channel. The harness changes only the output format to FITS for both implementations. [Input deck](../reference/fixtures/sariaf/inputs.in)
- **Host** was an x86-64 Linux container on an AMD EPYC 9V45. Each comparison used the CPU affinity and worker count specified above. Files were written to the same temporary filesystem with warm caches.
- **Builds** used Rust 1.100.0 with the default Cargo release profile and GNU Fortran 14.2 with the upstream GNU release flags (`-O3 -fopenmp -fPIC`). Rust was built from the code merged at `b97ebe8`. The Fortran source was `c76cb11` with the repository’s namelist declaration-order compatibility patch. [Fortran patch](../reference/upstream/gfortran15.patch)

The harness reads both outputs after every pair. It checks the camera coordinates, frame count, frequencies and sample count, then sums absolute pixel differences over all frames and divides by the sum of absolute Fortran pixel values. Machines with more than two cores, long snapshot sequences and other simulation formats require separate measurements.

## Repeat the comparison on Linux

Install a Rust toolchain, GNU Fortran, Make, pkg-config, the CFITSIO development library, GNU time, util-linux (`taskset`) and Python with NumPy and Astropy. From the Rust repository, build both executables:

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

Choose CPU IDs allowed by `taskset -pc $$`. The original one-worker run used CPU 1. The script sets the Rayon and OpenMP worker counts for both programs. The HARM comparison needs the original `dump040` and `harm.in.dist` in the built checkout.

```sh
taskset -c 1 python3 scripts/compare_camera_resources.py \
  target/release/grtrans "$upstream" > camera-run.json
```

To repeat the additional measurements with the same CPU limits:

```sh
taskset -c 1 python3 scripts/compare_camera_resources.py \
  target/release/grtrans "$upstream" --cases harm --workers 1 --repeats 4 > harm-1.json
taskset -c 1,2 python3 scripts/compare_camera_resources.py \
  target/release/grtrans "$upstream" --cases thindisk sariaf harm --workers 2 --repeats 4 > cameras-2.json
for size in 50 150; do
  taskset -c 1 python3 scripts/compare_camera_resources.py \
    target/release/grtrans "$upstream" --cases thindisk --thindisk-size "$size" --repeats 4 > "thin-$size.json"
done
```
