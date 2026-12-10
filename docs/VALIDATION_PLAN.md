# Validation plan and results

This plan answers: *how do we know the Rust port computes what upstream
GRTRANS computes, and how do we keep knowing it?*

## 1. Principles

1. Every claim of equivalence is backed by a checked-in fixture and a test.
2. Tolerances are the upstream project's own where they exist
   (`run_grtrans_test_problems_public.py`: 1e-2 relative for images and
   spectra, 5% for integrator cross-comparisons, 2e-2 for the toroidal case).
3. Intermediate quantities are validated separately from end-to-end results,
   so failures localize to a module.
4. Where the Rust implementation deliberately differs, the deviation is
   measured on the regression problems and the measurement is part of CI.

## 2. Test layers and current results

### Layer 1 — kernel fixtures (bit-level)

Fortran drivers (`reference/fortran/*.f90`) call upstream routines and dump
outputs; Rust unit tests compare. Current results:

| Kernel | Fixture | Result |
| --- | --- | --- |
| Bessel I0/I1/K0/K1/Kn | `test_bessel.txt` | ≤1e-14 rel (bit-level) |
| Carlson RF/RC/RD/RJ | `test_elliptic.txt` | ≤1e-14 rel |
| ZROOTS quartic | `test_zroots.txt` | ≤1e-13 rel |
| GEOMU (quartic-complex pixel) | `test_geomu.txt` | ≤1e-13 rel (iu, muf, roots, rff, imu integrals) |
| `polsynchpl` (12 points) | `test_polsynch.txt` | matches to all printed digits (17 s.f.) |
| `polsynchth`, `synchemis` | `test_polsynch.txt` | ≤8.7e-10 relative-to-row-max |
| `synchpl` | `test_polsynch.txt` | cols 1/5 (others uninitialized upstream) |
| FFJET fluid (`ffjet_vals`) | `test_ffjet_fluid.txt` | ≤1.4e-5 (f32 model; worst u3) |

### Layer 2 — ray fixtures (intermediate)

| Case | Fixture | Result |
| --- | --- | --- |
| geokerr production path, standard=1 nup=25 and 400 (MUFILL), standard=2 nup=1 | `test_geokerr.txt` | camera ≤1e-12; r/θ/φ/k ≤1e-11 (absolute floors for near-zero components); λ/t cancellation-limited (below) |
| FFJET pixel 6035 full chain (`debug=1`) | `ffjet_pixel6035_geodebug.txt` | ray ≤1e-9; fluid/frame ≤2.5e-6; emissivity after rotation/invariant ≤1e-4 (small ρ_Q); τ ≤3e-7 |

**Cancellation-limited quantities.** Upstream assembles the affine parameter
and coordinate time as differences of ~1e6-scale integrals (the divergent
baseline from the tiny starting u0 = 1e-4…1e-9): `λ_j = Λ_n − Λ_j`,
`t_j = T_1 − T_j`. Last-ulp noise in the baseline (~1.3e-9) therefore
appears in the differences; the port matches to that level (1e-8 absolute
floor in the tests). This is inherent to the upstream algorithm, not a port
defect.

### Layer 3 — end-to-end reference problems

The camera tests in `crates/grtrans/tests` replay fixtures produced by the original executable. The README lists the measured errors, samples included, and pass thresholds for six camera models. SPHACC checks the radial profile at zero-based frequency index 14, the full intensity cube and the spectrum integrated over the radial camera. [Current measurements](../README.md#validation) · [Original public regression](https://github.com/jadexter/grtrans/blob/c76cb11/run_grtrans_test_problems_public.py)

Run the same comparisons locally to print the errors for your platform.

```sh
cargo test --release -p grtrans --test reference_thindisk --test reference_ffjet \
  --test reference_sphacc --test reference_powerlaw --test reference_harm \
  --test reference_sariaf -- --nocapture
```

## 3. Transfer integration: the `radtrans_aux` interpolation quirk

Upstream integrates the transfer equation with ODEPACK LSODA (rtol=1e-6,
atol=1e-8, default camera hmax=0.1, integration window trimmed at τ=10). The Rust solver follows the upstream coefficient interpolation described below.

**The quirk.** `radtrans_aux` (radtrans_integrate.f90) reverses the affine
parameter array (`ss(1:npts)=s0(npts:1:-1)`) and locates the bracket
`[ss(lindx), ss(lindx+1)]` for the current λ, but then interpolates the
coefficients from `jj(indx)` and `jj(min(indx+1, npts))` with
`indx = npts-lindx+1`. In terms of the original (decreasing) array this
evaluates the values at the pair `(indx, indx+1)` over the λ bracket
`[s0(indx), s0(indx-1)]` — i.e. the values are taken from one sample deeper
than the λ bracket. At the edges of an emission region, where j jumps to
zero, the shifted interpolation therefore reaches the zero sample and
reduces the edge contribution.

**Measurement (POWERLAW pixel 10043, 1-based; see
`reference/fixtures/fortran`-style debug output).** Taking *upstream's own*
`debug=1` j/K arrays and integrating exactly:

| interpolation | I (normalized) |
| --- | --- |
| unshifted (natural) | 3.5007e-4 |
| shifted (upstream `radtrans_aux`) | 3.3520e-4 |
| **upstream LSODA output** | **3.3507e-4** |

The shifted result matches upstream's LSODA to 0.04%: the upstream solver is
accurate, but solves the ODE with shifted coefficients. The port reproduces
the shift deliberately (`transfer::lsoda`, with a comment); before doing so,
the four regression images differed from the reference by 1.7e-2 (FFJET),
1.8e-2 (SPHACC) and 5.1e-2 (POWERLAW). After reproducing the shift they
agree to ≤8e-4 (see the table above).

### Native LSODA validation

Rust implements the ODEPACK DLSODA path called by GRTRANS, including automatic Adams/BDF switching, a dense analytic Jacobian and interpolated output at each requested ray sample. The previous release used an exponential integrator. The Rust port covers both linear and experimental spherical Stokes transfer. Other ODEPACK solvers bundled with upstream have no GRTRANS camera call sites.

The [transfer driver](../reference/fortran/test_lsoda_transfer.f90) generates eight 15-point histories, covering each solver mode with one and four equations and weak and stiff absorption. It exercises the upstream optical-depth cutoff and a leading zero-emission sample. The regression checks every returned channel, its sample index, and the output length. Scalar and linear histories use a 1e-12 absolute floor and 2e-7 relative allowance. Four-component spherical histories use the requested solver tolerances of 1e-8 absolute and 1e-6 relative. With the adaptive angular equations, macOS and Linux differed by 1.05e-11 on one weak Q sample. The four linear histories matched every printed value on Linux x86-64. Use `scripts/build_fortran_fixtures.sh WORKDIR` with the built upstream tree to regenerate the fixtures.

The [stored SARIAF ray](../reference/fortran/test_lsoda_pixel.f90) exercises both scalar and polarized transfer using identical inputs in the two implementations. They returned 157 samples. With `atol=1e-8`, `rtol=1e-6` and `hmax=10`, both gave a final polarized-system I of 2.49949217e-8. At this intensity, the absolute tolerance is large. Independent 400,000-step RK4 gave 2.06914107e-8. A second Rust run with `atol=1e-15`, `rtol=1e-10` and `hmax=0.1` differed from RK4 by 3.46e-6 relative.

For the 3×3 SARIAF deck specified in §3.2, set `nvals=4` and run the two LSODA modes. Normalizing each channel's sum of absolute differences by that channel's sum of absolute reference values gives the following errors. Weak polarization can have large relative errors even when intensity agrees closely.

| Solver | I | Q | U | V |
| --- | ---: | ---: | ---: | ---: |
| LSODA | 5.6e-6 | 2.5e-3 | 8.7e-2 | 4.9e-5 |
| Spherical LSODA | 2.6e-6 | 3.2e-2 | 1.7e-2 | 9.8e-6 |

## 3.1 HARM intensity-only camera

The shipped HARM deck selects polarized thermal synchrotron coefficients and requests `nvals=1`. In `grtrans_driver.f90` the camera's `nvals` sets the transfer equation count. This run integrates `dI/ds = jI − αI I`. With `nvals=4` the same emission model supplies the polarized system.

Earlier Rust versions integrated the four-equation system for both settings. This caused a 4.8% normalized error in the 150×150 intensity image. With native LSODA, corrected dispatch and double-precision snapshot vectors through the coordinate transform, the error is **5.51e-4** against the original 1% criterion. On one-based pixel 5775 of the shipped deck, the scalar DELO and formal measurements agreed with Fortran to 9.1e-7 relative and native scalar LSODA to 2.1e-5. The reference image regression enforces the upstream threshold.

## 4. Upstream nondeterminism resolved deterministically

| Upstream | Resolution |
| --- | --- |
| `standard=2` camera leaves `TPRARR` unassigned (read by GEOKERR) | port uses 0; fixture driver zeroes it; standard=2 references verified insensitive |
| `standard=1` camera leaves `TPMARR`/`MUFARR` unassigned | port uses 0; fixture driver zeroes them |
| MUFILL writes up to KEXT elements past output arrays | port guards the writes (never read upstream) |
| `geodebug.out` header writes `fac` before it is computed | test does not rely on it |
| `synchpl` leaves columns 2–4, 6–11 uninitialized | only columns 1/5 are compared |
| `radtrans_aux` interpolates values one sample deeper than the λ bracket | reproduced deliberately (see §3); the dominant source of apparent integrator deviations |
| `get_weight` reads out of bounds when x is outside the table | port clamps to the edge interval (deterministic; affects only the innermost SPHACC points) |
| Fortran table literals with a leading decimal point (`.13733`) | extraction script handles them; the earlier naive parse (13733) was caught by the SPHACC end-to-end test and fixed |

## 5. Fixture regeneration and CI

```bash
scripts/build_upstream.sh /path/to/workdir     # fetch + patch + build
bash scripts/build_fortran_fixtures.sh /path/to/workdir
GRTRANS_UPSTREAM=/path/to/workdir/upstream \
  python3 scripts/gen_reference.py --outdir reference/fixtures --overwrite
python3 scripts/verify_fixtures.py             # checksums
```

`verify_fixtures.py` fails on any missing/mismatched fixture so tests cannot
silently skip. `.github/workflows/ci.yml` runs fmt, clippy, and the full test
suite (fixtures are checked in; no Fortran needed).

## 6. What would falsify equivalence

- A fixture mismatch beyond tolerance in any regression case.
- A kernel fixture mismatch (bit-level layers) that is not explained by an
  operation-order transcription bug.
- Any regression case where the Rust result matches the fixture only after
  tuning constants away from their upstream values.

## 3.2 SARIAF intensity and polarization

The 100×100 SARIAF reference also uses `POLSYNCHTH` with `nvals=1`. Its normalized image error decreased from 4.1e-3 to 3.90e-4 after correcting the equation count, and to **2.36e-6** with native LSODA. The [thick-pixel test](../crates/grtrans-transfer/tests/lsoda_thick_pixel.rs) checks the four-component transfer equation against an independent RK4 integration using the stored coefficients. The earlier comparison between its Stokes I and the upstream scalar intensity used different equations.

A separate 3×3 camera comparison covers scalar DELO, formal and LSODA dispatch with polarized thermal emissivity. With the shipped SARIAF input deck, set `nn=3,3,120`, `i2=9`, `gridvals=5,15,5,15`, `nvals=1` and `cflag=1`. Run `iname='delo'`, `'formal'` and `'lsoda'` in order. DELO and formal both select the upstream scalar quadrature and agree within 2.9e-8 in normalized image error. Native Rust LSODA agrees within 3.3e-6. The fixture columns hold the three original executable outputs.

## 3.3 Emissivity additions and the single-precision-literal quirk

BREMS, SYNCHTHBREMS, SYNCHTHAVNOABS and the three HYBRID emissivities were
ported and validated against a dedicated Fortran fixture
(`reference/fortran/test_emis_extra.f90`, 12-point grid spanning both
`thetae` branches):

| case | relative error |
| --- | --- |
| BREMS | **0.0** (bit-exact) |
| SYNCHTHBREMS | 1.0e-16 |
| SYNCHTHAVNOABS | 1.9e-16 |
| HYBRIDTHPL / HYBRIDTH / HYBRIDPL | 2.0e-12 |
| MAXJUTT / MAXCOMP (sel 6 and 0) | 1.1e-12 |

All three HYBRID emissivities were also run end-to-end on the POWERLAW fluid
against the upstream binary: 6.8e-4 each (the POWERLAW baseline). MAXJUTT
(6-weight ladder, delta=2) was also run end-to-end on POWERLAW: 6.6e-4,
validating the `otherargs` plumbing through the driver and the CLI deck
mapping (`nweights`/`delta`).

**Single-precision-literal quirk (BREMS).** `brememisHEROIC` writes the
proton mass as `1.67219e-24` (an `e`-exponent literal) and its fit
coefficients as bare decimals (`1.016`, `1.781`, ...). In Fortran these are
*single-precision* literals: they are rounded to f32 before being widened
into the f64 expressions. Porting them as f64 literals produced a systematic
~1.2e-7 relative offset (dominated by `rho^2`). Casting them to f32 first
(`1.67219e-24f32 as f64`, etc.) reproduces the upstream fixture **bit-for-bit**.
This is a general hazard when transliterating Fortran numeric literals: only
`d`-exponent literals and integer-valued constants are safely double.

## 3.4 PHATDISK + INTERP: component validation and two upstream defects

PHATDISK (Novikov–Thorne multicolor thin disk) and the INTERP emissivity were
ported and validated at the component level:

| component | result |
| --- | --- |
| flux table / radius & frequency grids (`test_phatdisk_fluid`) | aggregate 4.4e-22 (max rel 3.4e-7) |
| `phatdisk_vals` interpolation | aggregate 1.2e-7 |
| Keplerian four-velocity (`get_phatdisk_fluidvars`) | aggregate 4.3e-18 |
| `interpemis_noabs` (`test_interp`, in-grid/above-grid) | bit-exact (one point 5.4e-7) |

Two upstream defects mean there is **no valid upstream end-to-end reference**:

1. `load_fluid_model` calls `init_phatdisk` with the optional arguments. In
   that path `w`, `freq_tab`, `r_tab`, `om_tab` and `fnu_tab` are **never
   allocated** (they are only allocated in `read_phatdisk_inputs`, the
   namelist-file path), so the stock binary segfaults (`logf` on an
   unallocated array). A local patch runs the namelist-file path instead and
   sets the thindisk `rin/rout` from `fargs` (they are otherwise
   uninitialized, giving a degenerate zero-flux disk).
2. `interpemis_noabs` sets only the emission column and leaves the
   absorption columns of the K buffer **uninitialized**. The driver uses that
   garbage as the absorption: the geodebug for one pixel shows K1 ~ 1e5-1e6
   and tau ~ 1.5e8 (optically thick from garbage memory). The resulting
   PHATDISK image therefore depends on uninitialized memory and is not a
   meaningful reference.

We implement the intended no-absorption behavior (K=0) and validate the
components exactly (table above). The end-to-end test
(`reference_phatdisk.rs`) is a self-consistency check (finite, non-negative,
physically sensible image) rather than a comparison to the garbage upstream
image. INTERP also uses single-precision interpolation arithmetic
(`yix/xix/jslope/yy` are `real`), which we reproduce; below the frequency
grid the upstream reads `freqarr(0)` out of bounds (NaN) and we clamp to the
first segment instead (documented edge deviation).

## 3.5 SCHNITTMAN sharp hot spot

The Gaussian hot spot has a sharp cutoff. The original exponential substitute differed from upstream LSODA by 11% on this image. Native LSODA reduces that difference to 5.27e-5 in summed absolute error normalized by the reference image. DELO agrees with its own Fortran reference to 3.05e-7. Upstream LSODA and DELO differ from each other by 1.45e-2 on the same input. Both same-method comparisons run in CI. For source conversion, Rust uses `ncgsnth=rho` and `tcgs=0` where the original leaves values unassigned.

## 3.6 TOY: validated profile and velocity, documented aleph/bb defects

TOY (code-comparison toy) has two upstream defects: `aleph` is computed from
the *previous* call's `f%u` (stale/uninitialized) and `bb` is never assigned,
so the magnetic field is garbage. We make two documented deterministic
choices: compute the four-velocity first and evaluate `aleph` from it, and
use the standard toroidal normalization for `bb`. The well-defined parts are
fixture-validated:

| component | relative error |
| --- | --- |
| `toy_vals` (density and specific angular momentum) | 1.6e-17 |
| four-velocity (contravariant construction) | 6.7e-17 |

With a physically reasonable `l0` the velocity is real (a large `l0` makes it
NaN/superluminal). The end-to-end TOY+POLSYNCHPL test is a self-consistency
check (finite, physical image), since upstream's aleph/bb garbage means there
is no valid reference.

## 3.7 Thin-disk symmetry and outer radius

An unresolved axisymmetric disk viewed face-on should have zero net linear polarization. Individual pixels can still be polarized. Sum Q and U over the equal-area pixels before computing the fraction `hypot(sum Q, sum U) / sum I`. Summing the polarized intensity of each pixel first measures a different quantity.

Starting with the [THINDISK deck](../reference/fixtures/thindisk/inputs.in), set `nfreq=1` to use 2.41 × 10¹⁶ Hz. Set both `mumin` and `mumax` to the cosine of the inclination. We swept 37°, 10°, 3°, 1°, 0.3°, 0.1° and 0° with both executables on 100 × 100 and 200 × 200 grids. For the finer grid set `nn=200,200,1` and `i2=40000`. At 200 × 200, the Rust net fraction fell from 0.00505 at 37° to 1.44 × 10⁻¹² on axis. The face-on sum of the individual polarized intensities divided by total intensity remained 0.00215. The Rust regression checks both cancellation and the presence of local polarization.

With the fixture inclination and 100 × 100 grid restored, varying only the disk outer radius yielded these results. Brightness is the image-plane integral of Stokes I in camera coordinates. Relative L1 sums absolute differences across all pixels and four Stokes components, divided by the corresponding sum of absolute Fortran values. The reference executable used upstream revision `c76cb11` with the repository's gfortran compatibility patch.

| Outer radius (`frout`, gravitational radii) | Rust brightness | Relative L1 vs Fortran |
| ---: | ---: | ---: |
| 6 | 4,132.55 | 2.88 × 10⁻⁸ |
| 12 | 11,898.04 | 1.67 × 10⁻⁸ |
| 24 | 25,823.23 | 1.07 × 10⁻⁸ |
| 48 | 38,306.39 | 8.56 × 10⁻⁹ |
| 10⁸ (fixture) | 42,571.54 | 7.99 × 10⁻⁹ |

Observer distance was held fixed. The standard camera derives the inverse observer radius `u0` from the image-plane bounds. Changing the deck's `uout` would not independently vary the observer distance.

## Partial cameras and arrival times

For `nload > 1`, upstream `pgrtrans.f90` computes arrival times for pixels
`i1:i2` and normalizes using the entire camera array. Upstream allocates
`t0` without initializing the other pixels. This affects the emission time
even on pixels inside the requested range.

For a 6×6 SCHNITTMAN camera with the density emissivity, 200 samples,
DELO, `i1=5`, `i2=36`, `nt=2` and `dt=5`, the first frame's summed Stokes I
changed from 4.858×10¹⁴ to 3.574×10¹³ when the same Fortran executable on
Linux ran with `MALLOC_PERTURB_=255` (zero-filled allocations). Rust uses
zero for untraced arrival times. The regression compares both frame sums
against that defined reference. The full-camera comparison covers the
ordinary path where upstream assigns every entry.

## HARM snapshot time series

`fnt` is the number of formatted dumps in memory, newest first from
`findf`. The time between the newest two headers determines the simulation
step. A one-dump window uses the upstream default of 20. Fractional observer
steps accumulate until a new dump is due. Upstream `harm_vals` chooses the
snapshot for each ray point using Kerr–Schild look-back time and sets the
fractional **time** interpolation weight to zero. The Rust port preserves
this discrete time selection and bilinear spatial interpolation.

The Python regression takes every eighth cell in each dimension of the
shipped 256×256 dump and writes a sequence on that common 32×32 grid.
Density, internal energy, magnetic field and header time vary across dumps. With RHO, DELO and a
4×4 camera at 2.3×10¹¹ Hz, every tested frame agreed with the Fortran
executable to within 7×10⁻⁸ in normalized absolute pixel error. The
cases include `fnt=1, dt=10`, `fnt=2, dt=20, nload=2`, and
`fnt=3, dt=40` with a dump spacing of 20. This checks snapshot selection,
including overlapping windows. With `POLSYNCHTH`, the maximum per-frame
normalized error over all four Stokes components was 1.51×10⁻⁶ for the
two-dump window. Upstream shifts stored velocity components on advance but
omits the separate `u0_arr` copy. Rust keeps each complete snapshot together.
The test keeps the original velocity field fixed. A production sequence with
evolving velocities remains to be compared.

### PHATDISK four-Stokes reference

In `c76cb11`, `INTERPPOL` selects the same tabulated intensity as `INTERP`, with four equations and seven transfer coefficients. Only the Stokes I emissivity is assigned. Rust sets the other ten coefficient entries to zero. A reproducible Fortran comparison requires both a defined coefficient buffer and the namelist initialization path that allocates the PHATDISK grids.

To reproduce the two cameras in `crates/grtrans/tests/reference_phatdisk.rs` with gfortran:

1. In `emis.f90`, assign `K = 0d0` directly before the call to `interpemis_noabs` in the `einterp` branch of `calc_emissivity`.
2. In the PHATDISK branch of `load_fluid_model` in `fluid.f90`, use the following calls in place of its positional initialization call. The first sets the inner and outer radius. The second loads the table grids from a file.

   ```fortran
   call init_thindisk(real(a),mdott=real(fargs%mdot),mbht=real(fargs%mbh), &
                      rint=real(fargs%rin),routt=real(fargs%rout))
   call init_phatdisk(real(a),'phatdisk_interp.in  ')
   ```

3. Rebuild and run with this `phatdisk_interp.in` in the working directory.

   ```fortran
   &phatdisk
    nw=500, wmin=1e-4, wmax=1e4, nfreq_tab=100, fmin=1e10, fmax=1e15,
    rmax=1e4, nr=500, sigt=0.4, fcol=1.7
   /
   &thindisk
    mbh=620000000., mdot=1.57e15
   /
   ```

4. Starting from the shipped PHATDISK deck, use `ename='INTERPPOL'`, `iname='delo'`, `cflag=1`, `nvals=4`, `i2=9` and `gridvals=5,15,5,15`. Run `standard=2, nn=3,3,1` and `standard=1, nn=3,3,200`. Across the nine pixels, normalized absolute Stokes I errors were 3.3e-8 and 4.2e-8 respectively. Q, U and V were zero in both cameras.
