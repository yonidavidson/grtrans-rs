# Porting matrix

The tables identify the upstream feature, its Rust entry point and the inputs used to test it. Each reference section describes how to reproduce the comparison.

The [source inventory](SOURCE_INVENTORY.md#fortran-procedure-inventory) lists definitions and direct comparisons by Fortran file. Validation evidence is in
`docs/VALIDATION_PLAN.md` and `docs/REFERENCE_RESULTS.md`.

When adding or changing a comparison, update the workflow row in the README with the tested inputs, measured error and any limit on using the result. For direct procedure comparisons, add the routine and its test to `DIRECT_CHECKS` in `scripts/inventory.py`. Regenerate the source inventory and the README audit count together, using the pinned upstream checkout.

```sh
python3 scripts/inventory.py --upstream /path/to/grtrans --readme README.md
```

Linux CI checks both documents against that revision. The README workflow rows describe the scientific evidence for each feature.

## Core reference coverage

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `phys_constants.f90` | `core::constants` | done | verbatim constants |
| `math.f90` `tsum`, `zbrent` | `core::math` | done | scalar + array Brent |
| `interpolate.f90`, `hunt.f`, `locate.f` | `core::interpolate` | done | f64 + f32 variants (overload semantics) |
| `class_four_vector.f90` | `core::four_vector` | done | metric-carrying four-vector |
| `kerr.f90` | `core::kerr` | done | metric (f64/f32), frames, `calc_nullp`, comoving orthonormal frame, Walker–Penrose transport, polarization vectors, plunging/rms velocities, surface integrals |
| `bessel.f90` | `core::bessel` | tested | Bessel-function reference checks |
| `polint.f`, `polyvl.f` | `core::interpolate::{polint, polyvl}` | tested | Newton coefficients, polynomial values and derivatives through order nine |
| `chandra_tab24.f90` | `core::chandra` | done | f64 and f32 variants; table embedded |

### Integration and root finding

A native driver records scalar and batched Brent callback arguments as well as the returned roots. Cases include a reversed bracket, an endpoint root, a flat root reaching the 100-iteration limit, and a batch whose components converge at different times. Each array callback receives the full vector so a component stays paired with its own parameters. At the iteration limit the original returns its most recent iterate. The same driver exercises row-wise dot products, cumulative sums and trapezoidal integration with a repeated abscissa. All 754 values matched GNU Fortran on x86-64 Linux. Link the reference program with `math.o` and run it to regenerate `math_operations.txt`. [Fortran driver](../reference/upstream/math_operations.f90) · [Rust regression](../crates/grtrans-core/tests/math_operations.rs)

### Interpolation and polynomial evaluation

`polint` constructs single-precision Newton divided differences in the supplied node order. `polyvl` evaluates the interpolant and its derivatives at a point, returning zero for derivatives above the polynomial degree. A repeated node gives a Rust error with both indices and preserves the coefficient buffer at the point where Fortran returns. The standalone routines compiled from `polint.f` and `polyvl.f` use default REAL. The unused declarations in `interpolate.f90` specify incompatible double-precision arguments, so the reference calls the compiled single-precision routines directly.

The regression covers one through seven unsorted nodes, interpolation and extrapolation, zero through nine requested derivatives, ascending and descending bracketing, fractional indices, batch weights, and the 2D, 3D and 4D corner order in both precisions. All 1,289 numeric comparisons matched on x86-64 Linux, alongside exact bracket checks. The Fortran weight routines require an in-bounds bracket. Rust's single-precision helpers extend the nearest interval outside the grid. To regenerate, link the reference with `interpolate.o` and `interpolate_aux.o` at c76cb11 and run it in a writable directory. [Fortran program](../reference/upstream/interpolation_kernels.f90) · [Rust comparison](../crates/grtrans-core/tests/interpolation_kernels.rs)

### Modified Bessel functions

The synchrotron coefficients use the upstream piecewise approximations for I0, I1, K0 and K1, with upward recurrence for higher K orders. The large-argument K branch evaluates exp(−x) directly. At x = 710, K0 is approximately 2.1051×10⁻³¹⁰. Evaluating the reciprocal of exp(x) previously rounded that result to zero. The native order-zero recurrence selector returns K1 as in the pinned Fortran. Use `besselk0` for K0.

Twenty positive arguments cover the branch boundary at two and the decay into subnormal values. Among the tested integer arguments, the last positive result occurs at 741 and the first zero at 742. All 100 K outputs matched Fortran bit for bit on Linux. The regression allows eight units in the last place across platforms and requires agreement on which outputs are zero. Ninety further input and mask combinations compare ordinary and masked polynomials, including empty coefficient lists. All 180 outputs matched exactly. To regenerate both fixtures, link the driver against the original `bessel.o` and run it. [Fortran reference program](../reference/upstream/bessel_tails.f90) · [Rust comparison](../crates/grtrans-core/tests/bessel_limits.rs)

### Four-vector overloads

The 72 definitions in `class_four_vector.f90` cover constructors, assignment, indexing by array position, arithmetic, dot products, metric changes, normalization, copy/reset and display. Scalar Rust operations are on `FourVector`. Arrays use the same methods with iterators or array `map`. Stored components and the ten independent metric elements are public. `same_components` and `same_component_arrays` implement the upstream equality test, which ignores the metric. The latter returns false for two empty arrays as in Fortran.

The default constructor uses zero components and the Minkowski metric. `clear` zeros the metric as well. The single-precision normalization overload narrows the norm before checking machine epsilon and dividing the stored double-precision components. Rust retains the input metric for arithmetic whose output metric is undefined upstream. The regression checks the defined components and checks the metric on construction, assignment, copy and reset. For list-directed display it compares the four printed numeric values.

To regenerate, link the [Fortran program](../reference/upstream/four_vector_operations.f90) with `class_four_vector.o` at c76cb11 and run it. It writes `four_vector_operations.txt`. Four inputs include an ordinary spacelike vector, a vector between the two precision cutoffs, and a zero vector. The [Rust comparison](../crates/grtrans-core/tests/four_vector_operations.rs) checks both precisions and array/scalar operand orders.

### Kerr geometry and polarization

Four reference cases vary spin, radius, polar angle, radial direction and magnetic field. They cover the Boyer–Lindquist and Kerr–Schild metrics, velocity transformations, ISCO and plunging orbits, redshift, Walker–Penrose transport and both comoving orthonormal frames. One case has zero screen coordinates at zero spin, one has a zero magnetic field, and one has a field almost parallel to the ray. The production and historical angle bounds are 0.99 and 0.9999 in absolute cosine. For a vanishing projected field the historical routine leaves the two polarization components undefined. Rust exposes this as `None`. The historical frame also returns the numeric values printed by the native diagnostic. For a batch, the original prints the transported screen for the first sample, the maximum of each norm error and the maximum of the first projected-field product.

The regression compares 740 finite values and one NaN from the flux formula inside the disk edge. With GNU Fortran 14 on Linux, the largest error divided by `max(1, |reference|)` was 5.56×10⁻¹⁷ for double-precision paths and 2.99×10⁻⁸ for paths using default Fortran real or complex precision. Three angular-integral routines have separate tests. [Kerr regression](../crates/grtrans-core/tests/kerr_operations.rs) · [Angular-integral tests](../crates/grtrans-core/src/kerr.rs)

To regenerate, compile the [reference program](../reference/upstream/kerr_operations.f90) with the pinned project's `kerr.o`, `class_four_vector.o`, `math.o` and `phys_constants.o`. Run it in a writable directory. It writes `kerr_operations.txt`. Capture standard output in `kerr_frame_output.txt` and strip trailing spaces.

## Geodesics (validated against the production path)

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `INITIALIZE_CAMERA_GEOKERR` | `geodesics::geokerr::camera` | done | standard 1/2, `nrotype` 1/2 |
| `GEOKERR`, `INDEP_MUF`, `GEOMU`, `GEOR`, `GEOPHITIME` | `geodesics::geokerr` | done | camera 1e-12, direct ray quantities 1e-11; λ/t cancellation-limited (see plan) |
| Carlson integrals, Jacobi functions, ZROOTS/LAGUER, GAULEG | `geodesics::geokerr::{elliptic,special}` | done | RF/RC/RD/RJ 1e-14; quartic roots 1e-13 |
| `geodesics.f90` ray assembly | `geodesics::rays` | done | matches production `initialize_geodesic` |

Documented upstream quirks reproduced or resolved:

- `standard=2` leaves `TPRARR` unassigned; the port uses 0 (validated:
  standard=2 references are insensitive to it).
- `standard=1` leaves `TPMARR`/`MUFARR` unassigned; the port uses 0 (and the
  fixture driver zeroes them for determinism).
- The MUFILL path writes up to KEXT elements past the output arrays
  upstream; the port guards these writes (values are never read).
- `geodesics.f90` multiplies `phi0` by the f32 value of π
  (`acos(-1.)`); reproduced exactly.

### Laguerre polynomial roots

`laguer_with_iterations` returns the root and the one-based iteration count that upstream LAGUER writes to ITS. The original Rust `laguer` interface still returns the root. The solver scales complex quotients when the squared denominator would overflow or underflow and uses the original single-precision complex exponential when both Laguerre denominators vanish.

Ten direct comparisons span degrees one through six and include a repeated root and cubic coefficient scales of 10¹⁸⁰ and 10⁻¹⁸⁰. All iteration counts matched on Linux and the largest complex root difference was 1.12×10⁻¹⁶. For the repeated root both implementations stop on the polynomial residual while the forward root error is about 1.6×10⁻⁸. To reproduce, link the reference driver with the pinned `geokerr_wrapper.o`, capture standard output and run `cargo test -p grtrans-geodesics --test laguer_fixture`. [Fortran reference driver](../reference/upstream/geokerr_laguer.f90)

### Kerr radial integrals and ray timing

Two finite integration intervals exercise the two cubic and three quartic routines in `geokerr_wrapper.f`. Each test first computes Carlson’s symmetric integral RF, then reuses it for exponents −2 and −4. All 30 returned integrals and their cached RF values matched the Fortran results exactly on Linux.

A separate test passes actual roots and cached integrals from GEOMU to GEOPHITIME. It follows an ingoing ray with spin 0.9, angular momentum 6 and Carter constant 4, starting at inverse radius 0.01 and polar cosine 0.2. Five endpoints range from 0.01000001 to 0.14 and include the first polar turn. All turning counts match. The largest absolute difference across polar position, radial integral, radial and polar time and azimuth terms, and affine parameter was 5.69×10⁻¹⁴ on Linux. These measurements cover radial case 7 with four distinct real roots. Coincident roots and radial turning points require separate cases.

To regenerate, compile each driver with the original `geokerr_wrapper.o` at c76cb11 and save its standard output. Run `cargo test -p grtrans-geodesics --test geokerr_quartic` to compare Rust with both fixtures. [Integral driver](../reference/upstream/geokerr_integrals.f90) · [Ray driver](../reference/upstream/geokerr_quartic_ray.f90)

### Standalone geodesic records

`grtrans_geodesics::tabulated::TabulatedRay::read` reads one ray from a buffered stream and leaves it positioned at the next header. The header contains camera α, β and sample count. Each following record supplies inverse radius, cosine of polar angle, coordinate time, azimuth, affine parameter and two real-valued turning markers. The loader converts inverse radius and cosine to Boyer–Lindquist coordinates and resets the first coordinate time to zero, as upstream does. The format supplies positions only. The original camera driver always computes its own geodesics.

`TabulatedRay::position_at` interpolates a loaded position. For a computed ray, `Ray::point_at` returns both position and wave vector, and `Ray::initial_time` returns Boyer–Lindquist or Kerr–Schild coordinate time. The comparison reads two consecutive rays, tests repeated and omitted fields, continued records and Fortran exponents, then evaluates both endpoints and interior points of increasing and decreasing grids. It supplies explicit wave vectors for the interpolation comparison. The test checks each bracket exactly and uses 3×10⁻¹⁴ absolute tolerance for numeric fields.

To regenerate, link the reference program with `geodesics.o`, `geokerr_wrapper.o`, `class_four_vector.o`, `kerr.o`, `math.o`, `interpolate.o` and `interpolate_aux.o` from c76cb11. Run it beside `geodesic_records.in` to write `geodesic_records.txt`. [Fortran driver](../reference/upstream/geodesic_records.f90) · [Rust regression](../crates/grtrans-geodesics/tests/tabulated_ray.rs)

## Emissivity

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `emis.f90` dispatch, BB/FBB/BBPOL, lambda | `physics::emissivity` | done | THINDISK has a four-Stokes, 25-frequency [camera comparison](../README.md#validation) |
| `polsynchemis.f90` `polsynchpl` | `physics::polsynch` | done | matches Fortran to all printed digits on the fixture grid |
| `polsynchemis.f90` `synchpl` | `physics::polsynch` | done | columns 1/5 compared (others uninitialized upstream) |
| `bnu` | `physics::polsynch::bnu` | done | |
| `polsynchemis.f90` `polsynchth` (thermal) | `physics::polsynch` | done | validated via the polsynch fixture and HARM/POWERLAW end-to-end |
| `sympolemisth` (POLSYNCHSYMTH) | `physics::polsynch::sympolemisth` | tested | Pandya et al. thermal polarized synchrotron fit. All 11 coefficients compared at four points, including the low-temperature Faraday branch. A 6×6 SARIAF image using DELO agreed with Fortran to 4.6e-7 in normalized absolute error. |
| `rotate_emis`, `invariant_emis` | `physics::emissivity` | done | |
| `brememisHEROIC` (BREMS), SYNCHTHBREMS, SYNCHTHAVNOABS | `physics::polsynch::brememis_heroic`, `physics::emissivity` | done | `test_emis_extra` fixture: BREMS bit-exact, SYNCHTHBREMS 1.0e-16, NOABS 1.9e-16. Upstream single-precision-literal quirk reproduced (see VALIDATION_PLAN §3.3) |
| HYBRIDTH / HYBRIDPL / HYBRIDTHPL | `physics::emissivity` | done | compositions of polsynchth/polsynchpl; `test_emis_extra` ≤2.0e-12 + POWERLAW end-to-end 6.8e-4 for all three |
| `calcgmin.f90` and `fluid.f90::assign_source_params` | `physics::fluid::SourceParams::assign_tail` | tested with a convention | `stype=tail` fits the minimum Lorentz factor using `p2` and adjusts nonthermal density when it exceeds `gmax`. Twelve Fortran samples cover zero injection, zero temperature, and both cutoff branches. Two 6×6 SARIAF/DELO images with `p1=3.5, p2=3` agree within 5.1e-8 in each Stokes component (sum of absolute pixel differences divided by sum of absolute reference pixels). At `p2=3.5` upstream leaves three inverse-sine-term coefficients undefined. Rust gives this term zero amplitude. Compiling upstream `calcgmin.f90` with gfortran `-finit-local-zero` gives agreement within 6.6e-8 for the same camera at `gmax=1e5`. |
| MAXJUTT / MAXCOMP (`calc_maxjutt.f90`, `calc_maxcomp.f90`) | `physics::maxwell` | done | weighted polsynchth ladder; `test_maxwell` fixture 1.1e-12 (incl. MAXCOMP selection) + MAXJUTT end-to-end on POWERLAW 6.6e-4 (delta=2, 6 weights) |
| `INTERP` (`interpemis_noabs`) | `physics::emissivity::interpemis_noabs` | done | log-log interpolation incl. the f32 arithmetic; `test_interp` bit-exact; below-grid clamped (upstream OOB NaN). `INTERPPOL` selects four transfer equations and uses the same intensity table. The ten unassigned coefficients are zero in Rust. A [controlled Fortran comparison](VALIDATION_PLAN.md#phatdisk-four-stokes-reference) covers single-point and integrated images. |
| `BINS`, `HYBRIDTHBINS` | `physics::binned`, `physics::emissivity` | tested | Eight Fortran coefficient samples exercise the low-frequency cap, cut-off, zero population and zero field. Generated KORALNTH images exercise both scalar modes. |
| `rhoemis` and `coefindx` | `physics::emissivity` | tested cases | Density emission on SCHNITTMAN; all-on, all-off and Faraday-disabled FFJET comparisons against upstream. |

### Plasma assignment for emission models

The camera and standalone Rust callers use `Emis::assign_plasma` to assign density, magnetic field, temperature and tables for the active model. For a purely binned electron spectrum (`BINS`), Fortran updates the field and electron-bin densities and leaves the thermal density and temperature untouched. For `HYBRIDTHBINS` it updates those thermal fields too. In the historical source, three thermal synchrotron models also store the supplied nonthermal density. `Emis::assign_historical_plasma` reproduces that behavior.

The original active and historical routines each received two different sets of plasma values for every named model. The test seeds all destinations before the first call so that it can detect accidental writes, and uses nonsquare tables to distinguish point, frequency and bin order. All 1,888 stored values across 68 assignments matched exactly on Linux. These cases check array selection and layout. The coefficient and camera comparisons exercise the resulting radiation. [Native comparison](../reference/upstream/emis_plasma.F90) · [Rust regression](../crates/grtrans-physics/tests/emis_plasma.rs)

From the Rust checkout, use the pinned upstream build in `$upstream` and a separate directory containing the historical `emissivity.mod` and `emis_old.o` in `$historical`. Use absolute paths for both directories.

```sh
driver="$PWD/reference/upstream/emis_plasma.F90"
work=$(mktemp -d)
gfortran -fopenmp -I"$upstream" "$driver" "$upstream/libgrtrans.a" -o "$work/active"
(cd "$historical" && gfortran -DHISTORICAL -fopenmp -I"$upstream" "$driver" emis_old.o "$upstream/libgrtrans.a" -o "$work/old")
"$work/active" > "$work/active.txt"
"$work/old" > "$work/old.txt"
cmp "$work/active.txt" reference/fixtures/fortran/emis_plasma.txt
cmp "$work/old.txt" reference/fixtures/fortran/emis_plasma_old.txt
cargo test --release -p grtrans-physics --test emis_plasma --test emis_historical
```

### Emission model configuration and ray storage

The active camera and standalone Rust callers use `Emis::configure_model` to select the electron distribution. Power-law and hybrid models copy the cutoff and slope through single precision. Binned models take a new Lorentz-factor grid or reuse the grid from fluid conversion. Thermal and tabulated model setup leave the electron temperature and frequency table as supplied. In the historical module, each call to the polarized thermal model multiplies the stored temperature by the supplied ratio. `configure_historical_model` applies this rule.

Two successive configurations of every named model were compared with both original dispatchers. The driver also calls the empty interpolation and lambda setup routines and the active thermal setup routine directly on seeded arrays. Across 82 snapshots, all 1,684 sampled values matched on x86-64 Linux. The regression permits a scaled difference of 2×10⁻¹⁴ for floating-point bin arithmetic. [Native configuration driver](../reference/upstream/emis_model_setup.F90) · [Rust configuration comparison](../crates/grtrans-physics/tests/emis_model_setup.rs)

`Emis::initialize_with_tables` prepares scalar or Stokes buffers with the requested spectral and electron-bin dimensions. The original active module zeroes the radiation coefficients. Rust also gives defined initial values to arrays that the historical module leaves unspecified. The standalone interface accepts an already computed electron grid so that its centers and widths are usable before configuration. `release` retains the fields that survive the native cleanup, including the tabulated frequency grid, binned Lorentz factors and historical nonthermal densities where applicable. Dropping the Rust object frees its remaining storage.

The storage comparison uses zero-, one- and three-point rays and unequal spectral and bin dimensions across all 34 active and historical model names. It checks every listed array length after initialization and release, the supplied frame data, and the values of the arrays retained after release. Zero-length native arrays are compared by usable length. [Native storage driver](../reference/upstream/emis_storage.F90) · [Rust storage comparison](../crates/grtrans-physics/tests/emis_storage.rs)

To regenerate the fixtures, use the two builds in [plasma assignment](#plasma-assignment-for-emission-models). Repeat its commands with the drivers `emis_model_setup.F90` and `emis_storage.F90`. Their stdout matches the corresponding `.txt` and `_old.txt` files in `reference/fixtures/fortran`. Run `cargo test --release -p grtrans-physics --test emis_model_setup --test emis_storage`.

### Per-ray emissivity parameters

`EmisParams::initialize` sizes the minimum electron Lorentz factors and temperature ratios for a ray and copies the seven polarization transfer switches. `release` frees the ray arrays and clears the selection. The frequency table and Maxwellian decomposition arguments survive release. For the historical module, initialize with all seven switches and calculate with `Emis::calc_emissivity`, which writes all seven columns.

The comparison uses a one-point polarized blackbody so each of the seven opacity and Faraday columns can be observed before and after release. With the active module, all 128 boolean masks selected the same columns in both implementations. After release the original leaves all seven prefilled columns untouched. The historical module writes all columns at both stages. The comparison also checks the ray array lengths for zero through three points and preserves the supplied tables over repeated rays. Rust initializes new ray arrays to zero. Fortran leaves the values unspecified until the caller fills them. An allocated Fortran array of length zero and an empty Rust vector both have zero usable elements. [Native driver](../reference/upstream/emis_params.F90) · [Rust comparison](../crates/grtrans-physics/tests/emis_params.rs)

To reproduce the fixtures, use the two module builds in [plasma assignment](#plasma-assignment-for-emission-models), compile `reference/upstream/emis_params.F90` in place of `emis_plasma.F90`, and run both executables from a directory containing the original `ch24_vals.txt`. Compare stdout with `reference/fixtures/fortran/emis_params.txt` and `emis_params_old.txt`.

### Historical emissivity and standalone helpers

The same Rust coefficient kernels serve the active and historical modules. For historical polarized thermal emission, call `Emis::apply_historical_temperature_ratio` after assigning the plasma values. This multiplies each stored temperature by its single-precision ratio before calculating the coefficients. The active camera obtains electron temperature from the fluid conversion. The three-argument invariant transform updates only the emitted Stokes vector. The two-argument form scales both emission and opacity.

A reference driver builds directly against `emis_old.f90` and exercises all 12 selector names, power-law and thermal distributions, rotated polarization, redshift and optical depth. For `FBB` and `lambda` it calls the historical helper directly because the old generic dispatcher leaves those two coefficients undefined. The table case checks the intensity column assigned by the original. A second comparison covers `interpemis` with both emission and absorption tables, including preservation of caller-supplied values in the other columns. The largest relative difference across the historical comparisons on Linux was 3.0×10⁻⁹. [Historical Fortran driver](../reference/upstream/emis_historical.f90)

The active-module reference checks the numeric model IDs and equation counts of all 22 names and all five Gaunt-factor branches of `polsynch::brememis_gray`, plus exponential underflow. On Linux all six emission and absorption pairs matched exactly. The upstream `BREMS` camera uses the separate HEROIC prescription. [Active Fortran driver](../reference/upstream/brems_gray.f90) · [Rust regression](../crates/grtrans-physics/tests/emis_historical.rs)

To regenerate, compile the historical module in its own build directory with the pinned upstream module path on the include search path. Link the historical driver with `emis_old.o`, `math.o`, `polsynchemis.o`, `bessel.o`, `interpolate.o`, `chandra_tab24.o` and `interpolate_aux.o`, and enable OpenMP. Run with `ch24_vals.txt` in the current directory. The driver writes `emis_historical.txt`. Link the active driver separately with `emis.o`, `calc_maxjutt.o`, `calc_maxcomp.o` and the same support objects. Its standard output is `brems_gray.txt`.

The active HEROIC free-free comparison spans the relativistic temperature transition, the low-frequency approximation, the high-frequency cutoff and zero electron density. The threshold in the original is a default-real literal. Rust now uses its single-precision value before comparing with the double-precision frequency ratio. The largest relative difference across the twelve spectra was 1.70×10⁻¹⁶ on Linux. Both the HEROIC and emission-only interpolation routines have in-place interfaces that retain unrelated Stokes columns.

Seven table samples include grid points, interpolation, high-frequency extrapolation and nonpositive tabulated values. Each call starts with distinct values in all eleven coefficient columns. The largest relative difference in finite nonzero results was 1.13×10⁻⁷ against the active module. The comparison also checks zeros, native positive overflow and preserved columns. Six electron grids span one through 32 bins, including nearly equal bounds. All 59 centers and widths matched the native grid on Linux. The historical synchrotron wrapper is exercised directly for its three defined model branches, and the standalone lambda operation is checked on all 12 historical selectors.

With the upstream build in `upstream` and the compiled historical object in `historical_object`, set both paths to absolute locations. Run the following from the Rust repository root. The table driver writes its coefficient records separately from the original routine's console diagnostics.

```bash
work=$(mktemp -d)
gfortran -fopenmp -I"$upstream" reference/upstream/emission_tables.f90 "$upstream/libgrtrans.a" -o "$work/tables"
(cd "$work" && ./tables && mv emission_tables.txt active.txt)
gfortran -fopenmp -I"$upstream" reference/upstream/emission_tables.f90 "$historical_object" "$upstream/libgrtrans.a" -o "$work/old-tables"
(cd "$work" && ./old-tables && mv emission_tables.txt historical.txt)
for routine in brems_heroic emission_bins; do
  gfortran -fopenmp -I"$upstream" "reference/upstream/$routine.f90" "$upstream/libgrtrans.a" -o "$work/$routine"
  "$work/$routine" > "$work/$routine.txt"
done
cargo test --release -p grtrans-physics --test emission_tables --test emis_historical
```

## Fluid models

The [camera validation table](../README.md#validation) gives the measured end-to-end errors for THINDISK, FFJET, SPHACC, POWERLAW, HARM and SARIAF.

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `fluid.f90` dispatch/geometry | `physics::fluid` | done (ported models) | explicit state instead of module globals |
| `THINDISK` | `physics::models::thindisk` | done | four-Stokes images at 25 frequencies |
| `FFJET` | `physics::models::ffjet` | done | single-precision fluid fixture and four-Stokes image comparison |
| `SPHACC` | `physics::models::sphacc` | done | embedded profile tables, radial intensity profile, intensity cube and integrated spectrum |
| `POWERLAW` | `physics::models::powerlaw` | done | four-Stokes image on the nrotype=1 circular camera |
| `SARIAF` | `physics::models::sariaf` | done | fluid fixture at 2.3e-6 plus an intensity-only camera comparison (VALIDATION_PLAN §3.2) |
| `PHATDISK` | `physics::models::phatdisk` | done (intended no-absorption) | table/vals/fluid fixtures exact (4.4e-22 / 1.2e-7 / 4.3e-18); INTERP end-to-end self-consistent. Two upstream defects documented in VALIDATION_PLAN §3.4 (unallocated optional-arg arrays, uninitialized absorption) |
| `HOTSPOT` | `physics::models::hotspot` | done | fluid fixture 1.0e-7 (all four bl06 field models); POLSYNCHPL end-to-end 1.0e-3 |
| `SCHNITTMAN` | `physics::models::schnittman` | done | fluid fixture 1.3e-8; DELO end-to-end 3.05e-7 and native LSODA 5.27e-5 (VALIDATION_PLAN §3.5) |
| `TOY` | `physics::models::toy` | done (documented aleph/bb choices) | toy_vals 1.6e-17, four-velocity 6.7e-17; upstream aleph/bb garbage (VALIDATION_PLAN §3.6), self-consistency end-to-end |
| `NUMDISK` | `physics::models::numdisk` | tested on the distributed and generated tables | Four-byte Fortran records, f32 scales, lower-cell temperature lookup and zero-angle polarization. The Rust reader extends the upstream inner temperature floor outside the radial grid where upstream subscripts are undefined. An 8×8 table produced an identical 4×4 FITS image on Linux. The 136×136 table shipped upstream also has a [two-inclination reference case](#numdisk-distributed-temperature-table). |
| `HARM` | `physics::models::harm` | done | formatted dump reader, MKS→KS→BL transforms, LNRF velocities, 2D interpolation and rolling snapshot selection; fluid fixture 7.6e-6; 150×150 Stokes I image (VALIDATION_PLAN §3.1) |
| `HARM3D` | `physics::models::harm3d` | tested on generated formatted and binary snapshots | Single and rolling Chris White snapshots. Outer-grid samples use the last radius where upstream can index beyond the grid. [File format and test case](#harm3d-snapshot) |
| `KORAL`, `KORALNTH` | `physics::models::koral` | tested on generated data | Single and rolling axisymmetric snapshots with stored electron temperature. [Format and comparison](#axisymmetric-koral) |
| `KORAL3D`, `KORAL3D_DISK`, `KORAL3D_TOPJET`, `KORAL3D_BOTJET` | `physics::models::koral` | tested on generated 23- and 38-column volumes | [Comparisons and original-code conventions](#three-dimensional-koral) |
| `IHARM` | `physics::models::iharm` | tested on generated flat exports | MKS/MMKS, electron entropy and a moving snapshot window. [Reference conventions](#iharm-flat-exports) |
| `MB09` | `physics::models::mb09` | tested on generated snapshots | [Camera, moving snapshots, jet and wind power](#mb09-snapshots-and-power-profiles) |
| `HARMPI` | `physics::models::harmpi` | tested on generated snapshots | [Full and compact dumps, MKS/BL3, electron heating and time series](#harmpi-full-and-small-dumps) |
| `THICKDISK` | `physics::models::thickdisk` | tested on generated snapshots | [Field-line dumps, snapshot timing and shell diagnostics](#thickdisk-field-line-dumps) |

### NUMDISK distributed temperature table

The upstream Python driver selects `phatdiskm8st25.bin` for NUMDISK. The [fixture](../reference/fixtures/numdisk) includes the exact 136×136 table from c76cb11, its SHA-256 checksum and the two input decks. The camera traces 6×6 rays with BBPOL emission at viewing cosines 0.26 and 0.72, from 10¹⁴ to 4×10¹⁵ Hz at three logarithmically spaced frequencies. All 864 single-precision Stokes values from the Rust and Fortran FITS extensions were identical on x86-64 Linux, including zero circular polarization. The regression allows a per-image, per-component normalized absolute error of 2×10⁻⁶.

To regenerate, copy the fixture inputs and binary table into an empty directory, add `ch24_vals.txt` from the pinned source, then run the compiled upstream `grtrans` there. Read the six image extensions from `disk.fits` in order and reshape each to 36 rows of four Stokes components. Run `cargo test --release -p grtrans --test reference_numdisk` to replay the comparison. [Upstream table](https://github.com/jadexter/grtrans/blob/c76cb11/phatdiskm8st25.bin)

### HARM snapshot headers and polar columns

An explicit `fhfile` supplies the 26-field grid header for the entire snapshot window. The first field of each dump supplies its own time. With an empty header path, Rust reads the grid from the dump. Each radial column is one Fortran list-directed read of 34 values per polar cell. The parser accepts cells sharing a line, cells split across lines, repeated fields, commas and D exponents. It stores velocity and magnetic components in single precision after transforming the input double-precision four-vectors into Boyer–Lindquist coordinates.

The HARM initializer compares the simulation spin stored as a single-precision number with the double-precision camera spin. It accepts an absolute difference up to the single-precision literal `1e-4`. On the distributed dump, the original initializer allocated fluid arrays at both tolerance boundaries and returned before allocation one double-precision value beyond either boundary. Rust returns an input error on those same two cases. The test exercises the camera loader with an embedded header for a single image and a separate grid header for a time series. Link the reference driver with the original libraries and run it beside `dump040`. [Fortran driver](../reference/upstream/harm_camera_spin.f90) · [Camera test](../crates/grtrans/tests/reference_harm.rs)

On the distributed 256×256 dump, all ten grid and time values and all 168 stored field components from twelve cells matched Fortran on Linux when the HARM and Kerr modules were compiled with `-O0`. Comparing the same outputs between that build and the optimized upstream build gave a maximum difference of 9.30×10⁻⁵, measured as absolute difference divided by one plus the absolute reference. The fixture uses the scalar build. Link the reference program with the original modules, apply the usual namelist declaration-order fix for current gfortran, and run it beside the distributed `dump040`. [Fortran program](../reference/upstream/harm_snapshot.f90) · [Stored fields and header test](../crates/grtrans-physics/tests/harm_fixture.rs)

Run the moving-velocity camera generator with `--packed` to write a separate grid header and wrap each polar column after every 61 fields. Each dump's header contains only its timestamp and 25 zeros. The corrected Fortran executable produced the same 192 Stokes values as the ordinary three-frame fixture. The wheel tests also compare packed and ordinary inputs directly for single dumps and sequences. [Reference generator](../reference/upstream/regenerate_harm_moving.py) · [Camera regression](../tests/python/test_harm_moving.py)

### HARM and HARMPI fluid sampling

The HARM sampler was exercised at 144 radius and polar-angle combinations in the distributed `dump040`. The native camera-facing wrapper produced identical output to the direct sampler. The Rust comparison checks density, pressure, magnetic-field magnitude, magnetic norm and all components of the velocity and magnetic four-vectors. The maximum absolute difference divided by `max(1, abs(reference density))` was 7.63×10⁻⁶ on Linux. It occurred in the time component of the velocity at the innermost sampled radius. [Fortran driver](../reference/fortran/test_harm_fluid.f90) · [Rust reference test](../crates/grtrans-physics/tests/harm_fixture.rs)

The HARMPI comparison uses the public sampling and time-advance wrappers together with the documented correction to the native snapshot window. It covers generated compact dumps with and without electron heating, including four entropy channels. The direct and wrapper drivers produced byte-identical records, and all 2,208 sampled values matched Rust on Linux. [Native setup and correction](#advancing-a-loaded-fluid-model) · [Rust reference test](../crates/grtrans-physics/tests/harmpi_window.rs)

To reproduce, compile each driver against the pinned upstream archive. Link the corrected HARMPI object first for that model. For HARM, put the distributed `dump040` in the working directory and compare stdout from the executable run first with no argument and then with `dispatch`. For HARMPI, run the same two modes in an empty directory and compare their `window.txt` files.

### HARM moving-velocity reference

The three-frame 230 GHz comparison uses a 32×32 subsample of the public HARM dump. A boost along the magnetic field in each fluid cell changes the velocity and field together while preserving four-velocity normalization, fluid–field orthogonality and magnetic field strength. Two stored snapshots supply each frame, with light-travel-time look-back enabled. On the 4×4 DELO camera, the largest normalized pixel errors across frames were 2.87×10⁻⁷ (I), 4.92×10⁻⁵ (Q), 1.99×10⁻⁶ (U) and 1.08×10⁻⁵ (V). Each denominator is the sum of absolute reference pixels for that frame and Stokes component.

The original update copies one fewer cell than its destination and leaves its older time component of velocity in place. The initial frame agrees between the original and corrected builds. For the next two frames the original differs from the corrected reference by up to 1.28 times a component's absolute pixel sum. Rust retains the complete state of each dump. To regenerate the fixture, apply [the HARM series patch](../reference/upstream/harm-series.patch) to c76cb11, rebuild, and run `python reference/upstream/regenerate_harm_moving.py PATH_TO_GRTRANS` with NumPy and Astropy.

### HARM snapshot window

How many dumps a camera keeps and how often it renders a frame are independent settings. The moving-velocity fixture exercises one, two and three stored dumps, with observer intervals of 10.125, 20, 40 and 80 simulation time units. It covers a frame that reuses the same dump, a fractional interval carried into the next frame, partial replacement and a jump beyond the entire window.

The bounds-checked original failed on a 1,024-element density slice whose source contained 1,023 elements. With the documented HARM series correction, every element of the ten stored fluid fields agreed with a fresh load of the same dumps at each of the 13 stages (245,760 comparisons, including matching undefined cells). The native driver also verifies the extents and release of all 15 buffers. The Python binding test compares the Rust movie with fresh Rust cameras at the indices reported by Fortran. All 832 Stokes samples matched exactly on Linux. The separate three-frame test above compares the actual pixel values with Fortran.

To regenerate the index table, compile the [window driver](../reference/upstream/harm_window.f90) against the corrected HARM build described above. In the repository root, create the dumps in an empty directory with the following command, then run the driver from that directory. It writes [harm_window.txt](../reference/fixtures/fortran/harm_window.txt). The [binding regression](../tests/python/test_harm_moving.py) runs in the wheel test suite.

```sh
PYTHONPATH=tests/python python -c 'from pathlib import Path; from test_harm_moving import write_sequence; write_sequence(Path.cwd(), Path("/path/to/empty/directory"))'
```

## Transfer

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `radtrans_integrate.f90` delo | `transfer::radtrans_integrate_delo` | done | exact scheme; agrees with the exact ODE solution to ~0.4% on FFJET |
| `radtrans_integrate.f90` formal | `transfer::radtrans_integrate_formal` | done | `calc_O` matrix exponential |
| quadrature | `transfer::radtrans_integrate_quadrature` | done | |
| LSODA (`opkdmain.f`, `opkda1.f`, `opkda2.f`, `odepack.f90`) | `transfer::odepack`, `transfer::lsoda` | GRTRANS dense-Jacobian path tested | Adams/BDF switching, dense output, optical-depth trimming, and scalar or four-equation histories. The standalone DLSODA session also supports banded Jacobians. [Standalone API](#standalone-dlsoda) [Validation](VALIDATION_PLAN.md#native-lsoda-validation) |
| Spherical Stokes (`lsodasph`) | `transfer::lsoda` | Tested, experimental upstream | Angular RHS, analytic Jacobian, upstream initial state and conversion to I/Q/U/V. Weak and stiff histories have Fortran fixtures. Coordinate singularities occur at zero polarized amplitude or a polar angle with zero sine. |

### Standalone DLSODA

Rust callers can use `grtrans_transfer::odepack::{Lsoda, Options, System, Task}`. Initialize `Lsoda::new` with the first target, initial state, and per-component relative and absolute tolerances. Pass a right-hand-side closure for a numerical dense Jacobian (JT=2) or implement `System::jacobian` for JT=1. The state supports all five output tasks, including single steps, mesh-point output and critical-time limits in either time direction. `derivative(t,k)` evaluates the interpolating polynomial over the last accepted step (DINTDY). Clone the session to save and restore its step history.

All 80 reported states from a stiff two-component problem are checked against c76cb11 in both directions. The reference includes the state, first and higher interpolated derivatives, last step size, current and last orders, number of evaluations, current and last methods and switch time. The step, method, order and evaluation counts matched exactly. The regression permits 5×10⁻⁸ times one plus the absolute reference for floating-point outputs. Camera calls use the same session with their original scalar tolerances and critical-time boundary.

Compile and link the [reference program](../reference/upstream/odepack_session.f90) with the upstream `odepack_aux.o` object and `-fopenmp`. Its standard output is the fixture with one row per solver return. This standalone comparison covers dense DLSODA. The source also includes DLSODE, DLSODES, DLSODAR, DLSODPK, DLSODKR, DLSODI, DLSOIBT and DLSODIS. DLSODE, DLSODAR, DLSODI, DLSOIBT, DLSODES, DLSODIS, DLSODPK and DLSODKR are covered below. The continuation sections cover structural changes for DLSODE, DLSODA and DLSODAR. The implicit continuation comparison below covers method and matrix-layout changes for DLSODI and DLSOIBT. The Krylov drivers can also change methods, correctors and preconditioning. Both Krylov drivers support reducing the active equation count. DLSODES can rebuild its sparse structure and reduce the active equation count. DLSODIS can rebuild the mass and residual Jacobian structures and reduce the equation count. Both sparse drivers report work lengths and matrix structure after successful preprocessing. Behavior with short arrays and additional failure outputs remains under comparison.

Use `set_step_limits(StepLimits { min_step, adams_order, bdf_order })` before advancing a session. A zero order selects the native maximum. Fixed-method drivers use the limit for the selected method. `set_tolerances` changes component tolerances between advances. After an excessive-accuracy error, `tolerance_scale()` returns the original work-array recommendation (TOLSF).

The reference driver runs DLSODA and both DLSODE methods with order caps 1–3 in both directions and loosens tolerances midway. All 72 returns matched exactly on Linux for time, state, last accepted step, order and evaluation counts. Two more cases exercise an HMIN convergence failure and the TOLSF recommendation. Link the driver against the pinned `odepack_aux.o` with OpenMP to generate `ode_step_limits.txt`. [Fortran driver](../reference/upstream/ode_step_limits.f90) · [Rust regression](../crates/grtrans-transfer/tests/odepack_session.rs)

After a repeated local-error or corrector-convergence failure, `step_failure()` distinguishes the native −4 and −5 statuses and reports the one-based component with largest weighted correction (IMXER). Tied magnitudes select the first component. If matrix setup fails before the corrector produces a vector, Rust returns an absent component. Implicit sessions expose the final residual at the restored mesh point through `final_residual()` on excess work and on these two step failures.

The 100 native failure returns cover DLSODA, fixed Adams and BDF in DLSODE, functional DLSODPK and dense DLSODI. Tests change time direction, component weights, and the location of the dominant component. All statuses, component indices and evaluation counts matched Fortran. The 60 implicit residual components agreed within 10⁻¹³ absolute. Regenerate by linking the [Fortran driver](../reference/upstream/ode_failure_component.f90) against the pinned `odepack_aux.o` with OpenMP. [Rust regression](../crates/grtrans-transfer/tests/ode_failure_component.rs)

Set `Options::bandwidth` to `Some((ml, mu))` for a Jacobian with `ml` lower and `mu` upper diagonals. For an analytic band (JT=4), implement `System::banded_jacobian` and fill the matrix by mathematical row and column. With an RHS alone (JT=5), the solver evaluates disjoint columns together. Both use compact LINPACK band storage and partial pivoting. The dense camera path retains its original analytic Jacobian.

The [banded reference driver](../reference/upstream/odepack_band.f90) links against the same upstream object. It advances a stiff seven-equation system on upper, tridiagonal and lower bands. Both Jacobian modes enter BDF. The 24 outputs, step counts, RHS and Jacobian evaluation counts, and orders all matched the recorded Fortran values on x86-64 Linux. The portable regression allows an absolute error of 10⁻¹⁰ times one plus the absolute reference for each state component. A separate linear-system test forces a pivot that fills an extra diagonal.

### DLSODA and DLSODAR continuation

After an accepted step, `reconfigure_lsoda` or `reconfigure_lsodar` can change the Jacobian layout, minimum and maximum step sizes, and per-call step limit. `reduce_lsoda::<M>` and `reduce_lsodar::<M>` create a continuation using the first M equations and the existing history. The initial history leading dimension and order limits survive the change, including an automatic switch to BDF. With finite workspace bounds, a proposed layout must fit the current method.

On two three-equation decay problems, 240 native returns cover both time directions, repeated output times, critical-time stops, analytic and numerical Jacobians, dense and banded storage and a reduction from three equations to two and then one. Against unmodified Fortran all mesh times, required lengths, accepted-step counts, Jacobian counts, and integration orders matched on Linux. The largest state difference was 8.60×10⁻³⁷. [Unmodified Fortran results](../reference/fixtures/fortran/lsoda_changes.txt) · [Rust comparison](../crates/grtrans-transfer/tests/lsoda_changes.rs)

The pinned driver's ISTATE = 3 path saves a new Jacobian selector (`JTYP`) but updates the active stiff corrector (`MITER`) only when switching into BDF. Rust uses the requested Jacobian on the next internal step. In 96 of the 240 returns the cumulative RHS evaluation count differed from unmodified Fortran, by up to 21 calls. A second native run refreshes the active selector and the finite-difference scale at the new workspace location. The Rust states, times and all counters matched that run exactly on Linux. [Reference correction](../reference/upstream/lsoda-jacobian-change.patch) · [Affected rows and corrected RHS counts](../reference/fixtures/fortran/lsoda_changes_corrected_rhs.txt)

Link the [driver](../reference/upstream/lsoda_changes.f90) against the original `odepack_aux.o` with OpenMP and run it to regenerate `lsoda_changes.txt`. In a second build, apply the reference correction to `opkdmain.f` before compiling `odepack_aux.f`, relink and run the same driver. To reproduce the compact second fixture, record the one-based row number and the corrected value wherever column 19 (NFE) differs between the two outputs.

### DLSODA and DLSODAR workspace limits

`lsoda_work_lengths()` and `lsodar_work_lengths()` report IWORK(17:18), the real and integer word counts sufficient for either Adams or BDF. The default Rust sessions allocate their own storage. To reproduce a Fortran caller’s LRW and LIW, use `set_lsoda_work_lengths` or `set_lsodar_work_lengths`. An initial capacity too short for Adams gives `InvalidInput` (ISTATE = −3). A session that runs out of capacity when switching to BDF returns `InsufficientWorkspace` (ISTATE = −7). Increase the limits on that session and repeat the advance to retain its accepted state and history.

A stiff eight-equation problem exercises dense and banded Jacobians, an Adams order cap, two event functions, short real and integer workspaces separately and together, and a second insufficient resize before recovery. Across 52 native returns the status, required lengths, accepted step and evaluation counts, and method identifiers matched. The returned states and mesh times agreed exactly on Linux. To regenerate the fixture, link the native driver against the pinned `odepack_aux.o` with OpenMP. [Fortran reference](../reference/upstream/lsoda_workspace.f90) · [Rust regression](../crates/grtrans-transfer/tests/lsoda_workspace.rs)

### Time steps below machine resolution

A nonzero step can round the next mesh time to the current time in floating-point arithmetic. ODEPACK still attempts the step. An accepted step can change the solution and its derivative history while returning the same timestamp. Adaptive growth can eventually move the timestamp. If a maximum step size prevents that, the ordinary per-call step limit applies. `OdeSession::time_resolution_warnings()` reports the cumulative native NHNIL count.

On the equation y′ = 1 starting at t = 2⁵⁰ with |H₀| = 2⁻¹², 80 returns matched Fortran exactly on Linux. The comparison exercises DLSODA, DLSODE, DLSODAR and DLSODPK in both integration directions. It checks mesh and output times, state, accepted and proposed step size, evaluation counts, integration orders, warning counts, and retry after excess work. Link the native driver against the pinned `odepack_aux.o` with OpenMP to reproduce the fixture. [Native driver](../reference/upstream/ode_time_resolution.f90) · [Rust regression](../crates/grtrans-transfer/tests/ode_time_resolution.rs)

### Fixed-method workspace limits

Use `dlsode_work_lengths` for the real and integer word counts reported in IWORK(17:18). The optional `set_dlsode_work_lengths` applies those capacities to initial or continued fixed-method sessions. An undersized array produces `InvalidInput` (ISTATE=−3). The setter checks pending configuration changes as well. If a new Jacobian layout or order raises the requirement, increase the capacity before changing the configuration. An unsuccessful request preserves the last accepted solver history.

The four-equation reference exercises all 12 DLSODE method flags. It checks exact, oversized and one-word-short allocations independently for both work arrays, before the first step and after interpolation. All required sizes, 48 rejections, accepted step counts and returned states matched Fortran across 120 returns on Linux. Link the reference driver with `odepack_aux.o` and `-fopenmp` at c76cb11 to regenerate `dlsode_workspace.txt`. [Fortran driver](../reference/upstream/dlsode_workspace.f90) · [Rust comparison](../crates/grtrans-transfer/tests/dlsode_workspace.rs)

### Fixed-method DLSODE

Call `grtrans_transfer::odepack::dlsode` with the same state, tolerance and step options, plus `Method::Adams` or `Method::Bdf` and an `Iteration`. Functional iteration corresponds to MF=10/20. Chord iteration uses the full or banded Jacobian supplied by the system, or finite differences, for MF=11/12/14/15 and 21/22/24/25. Diagonal iteration implements MF=13/23. Fixed-method runs use the original weighted root-mean-square norm and corrector convergence test.

`reconfigure_dlsode` makes an ISTATE=3 change on an initialized session. It accepts a new Adams or BDF method, functional, diagonal or chord corrector, dense or banded Jacobian layout, order and step limits, and maximum steps per advance. The new configuration takes effect on the next internal step. `reduce_dlsode::<M>` returns an independent continuation of the first M equations with the existing history. Fortran’s initial history dimension NYH is retained in `dlsode_work_lengths()`, which reports IWORK(17:18). `next_step()` reports RWORK(12).

The [native continuation driver](../reference/upstream/dlsode_changes.f90) exercises three sequences in both directions. Each sequence includes parameter-change calls that return an already computed point, later advances and critical-time stops. One sequence reduces three equations to two and then to one. All 108 native returns matched on Linux for the active state, internal time, last and next step size, order, counters and workspace sizes. The regression compares integer outputs exactly, allows 10⁻⁷ absolute error for returned times and state, and 5×10⁻⁷ for adaptive mesh diagnostics. After 445 accepted steps, macOS differed from the Linux Fortran mesh time by 1.03×10⁻⁷. Link the driver with the pinned `odepack_aux.o` and OpenMP to regenerate `dlsode_changes.txt`. [Rust comparison](../crates/grtrans-transfer/tests/dlsode_changes.rs)


The [native driver](../reference/upstream/dlsode.f90) exercises all 12 flags forward and backward. It uses automatically selected initial steps and vector tolerances for a three-equation system with different decay rates. Build it with c76cb11's `odepack_aux.o` and `-fopenmp`. Its 96 states matched the recorded Fortran outputs on x86-64 Linux, including accepted steps, evaluations, Jacobian builds and integration orders. The portable state tolerance is 5×10⁻⁹ times one plus the absolute reference value.

### Changing event functions after a root

`Lsodar::with_event_count::<H>()` and `Lsodkr::with_event_count::<H>()` return an independent continuation after a reported root. Supply the H new event functions on the next advance. The new functions are evaluated at the previous root, and the solver checks the remainder of the already accepted step. H = 0 disables detection. If a root interrupted a single-step return, the next single-step call first returns the pending mesh point. Changing the count after an ordinary return gives `InvalidInput`, as in Fortran.

The reference driver grows one event to three, detects two simultaneous events, reduces three to one, and disables events before ordinary and critical-time single steps in both integration directions. The fixtures contain 36 DLSODAR and 28 DLSODKR returns. The successful continuation cases check state and time to 10⁻¹³ absolute, with exact event flags, evaluation counts and integration orders. [Native driver](../reference/upstream/lsodar_event_changes.f90) · [Rust regression](../crates/grtrans-transfer/tests/lsodar_event_changes.rs)

With a 41-word real workspace, growing from one event to three interrupts DLSODAR with ISTATE = −7. In the native fixture this failed change has already relocated the work arrays. After enlarging them the forward run reports y = 1.24 at t ≈ 0.08 for y′ = 1, y(0) = 1. Rust preserves the original session when the resize fails. Retrying with sufficient space reproduces the uninterrupted run, including y = 1.08 at that root. Link the reference driver with the pinned `odepack_aux.o` and OpenMP to reproduce both files.

### Saving and restoring ODEPACK sessions

Clone an `OdeSession`, `Lsodar`, `Lsodpk` or `Lsodkr` to branch a Rust integration in memory. The clone includes integrator history, workspaces, counters and event-search state. Callers that keep mutable data inside an RHS or preconditioner manage that data separately. In 78 native returns across the six save routines, the driver interleaves independent forward and backward integrations and branches the forward integration at its first return. The two event drivers branch immediately after a reported root. Fortran and Rust agree on the states and times to a scaled tolerance of 3×10⁻¹¹. All compared step, RHS, Jacobian and event counts, orders and root flags agree. [Native driver](../reference/upstream/ode_checkpoint_sessions.f90) · [Rust regression](../crates/grtrans-transfer/tests/ode_checkpoint_sessions.rs)

For native-format data, `odepack::checkpoint::CommonLayout` reads and writes the original RSAV and ISAV prefixes for DSRCOM, DSRCMS, DSRCMA, DSRCAR, DSRCPK and DSRCKR. A separate reference checks every packed word, preserved tail and restored COMMON field, including blocks outside each routine's scope. These images contain only the native COMMON blocks. They can be inspected or repacked in Rust. Continuing a Fortran run also requires the driver's work arrays and the caller's state. A Rust session checkpoint uses the Rust session type. [Native word comparisons](../reference/upstream/ode_common_blocks.f90) · [Rust regression](../crates/grtrans-transfer/tests/ode_common_blocks.rs)

DSRCKR at c76cb11 writes DLS002 integers 3 and 4 (NSLJ and NJEV) to ISAV(40:41), then overwrites both with root-search integers. The Rust native-format interface reproduces this overlap. An owned Rust session preserves both fields. Across 13 DLSODKR returns the pinned routine reported a different cumulative fresh-Jacobian count on 11 returns. Moving the root integer start two words forward in both native jobs reproduced all 13 Rust counts. The other recorded values agreed with unmodified Fortran. [Two-offset reference correction](../reference/upstream/dsrckr-offset.patch)

To regenerate, link each native driver separately against the original `odepack_aux.o` with OpenMP and run it in a writable directory. For the corrected counter record, rebuild `odepack_aux.o` with the linked patch, rerun `ode_checkpoint_sessions` and keep the lines beginning with `switch ` in `ode_checkpoint_switches.txt`.

### Event detection with DLSODAR

`RootSearch` exposes DROOTS independently of the integrator. Give it the initial bracket and the vector of event values at each end. `action()` requests an evaluation or reports a located root, an exact root at the right endpoint, or an interval without roots. Pass trial values to `supply()` and inspect the final endpoints and event flags. DLSODAR and DLSODKR use this same search. On 20 forward and backward intervals, the regression checks all 126 requested trial points, bracket endpoints and values, final flags and native return modes. The allowed scaled error is 2×10⁻¹⁴. Rust uses the midpoint if the secant product overflows and terminates when the bracket cannot shrink further in floating-point arithmetic. Regenerate by linking the driver against the original `odepack_aux.o` with OpenMP. [Native driver](../reference/upstream/ode_root_brackets.f90) · [Rust regression](../crates/grtrans-transfer/tests/ode_root_brackets.rs)

A second driver records the original DRCHEK calls made by DLSODAR. Its 30 cases cover initial checks, continuation after reporting a root, checks after accepted steps, simultaneous roots, an initial event that stays zero and intervals with no root. Rust reproduces all 286 callback evaluations with absolute tolerance 3×10⁻¹³ on time, state and event values. The regression also checks driver outputs and event counts against the recorded calls. The original routine ran 30 initialization, 80 continuation and 120 accepted-step checks. [Native driver and recorder](../reference/upstream/ode_event_checks.f90) · [Rust comparison](../crates/grtrans-transfer/tests/ode_event_checks.rs)

To regenerate the DRCHEK trace on Linux, compile the three original ODEPACK source files separately and redirect the driver's external DRCHEK reference to the recorder. The recorder immediately calls the original implementation with the same arguments.

```sh
gfortran -O1 -fopenmp -fallow-argument-mismatch -c "$upstream"/opkdmain.f "$upstream"/opkda1.f "$upstream"/opkda2.f
objcopy --redefine-sym drchek_=record_check_ opkdmain.o driver.o
gfortran -fopenmp "$repo/reference/upstream/ode_event_checks.f90" driver.o opkda1.o opkda2.o -o event_checks
./event_checks
```

Use `grtrans_transfer::odepack::Lsodar<N, G>` with an RHS and a function returning an array of `G` event values. Each `advance` returns the time, state and flags for the events found there. After a root, call `advance` again to search the rest of the step. As in DROOTS, sign changes and exact zeros at sampled points are detectable. A tangency between samples can be missed.

The [Fortran program](../reference/upstream/dlsodar.f90) uses a two-component oscillator with five event functions. It checks a zero at the initial time, simultaneous state-dependent events, nearby crossings, and repeated crossings of the same function. Compile against c76cb11’s `odepack_aux.o` with `-fopenmp`. Its 204 returns cover all five tasks forward and backward. The regression requires identical event flags, event evaluation counts and step counts, and an absolute difference of at most 2×10⁻¹² for time and state.

### Linearly implicit systems with DLSODI

Use `grtrans_transfer::odepack::Lsodi` for equations of the form A(t,y)y′ = g(t,y). Implement `ImplicitSystem` to return the residual g − A y′ and add the mass matrix A. Supply a residual Jacobian at fixed y′, or let the solver difference the residual. Both paths support dense and compact band matrices with Adams or BDF integration. For a nonsingular A, the solver can compute the initial derivative. With an algebraic constraint, supply a consistent initial state and derivative. The residual callback can request that a trial state be retried or that integration return control to the caller.

The [Fortran reference](../reference/upstream/dlsodi.f90) links against c76cb11’s `odepack_aux.o` with `-fopenmp`. A five-component problem tests a state-dependent mass matrix, off-diagonal coupling and both directions. The 160 outputs include all eight method flags on nonsingular systems and all four BDF flags on a system with one algebraic constraint. On x86-64 Linux the reported states matched exactly. The regression allows 2×10⁻⁸ absolute state error and requires identical steps, residual and Jacobian evaluations, and last and next orders. These cases use interpolated output (ITASK=1).

### Implicit method and layout changes

After an accepted step, `reconfigure_dlsodi` changes the method, analytic or numerical Jacobian, dense or banded matrix layout, order cap and step bounds on the same solution history. `reconfigure_dlsoibt` supports the same controls and can repartition a block-tridiagonal system. Both drivers report the pending layout’s required real and integer workspace through `work_lengths`.

A native eight-equation diagonal mass-matrix problem runs six phases in both time directions. It switches between Adams and BDF, changes the Jacobian callback, varies the bandwidth or block size, tightens step and order bounds, requests interpolation at the previous output time and lands on critical times. Across 72 returns all eight components, returned and internal times, step sizes, evaluation counts, orders and workspace lengths matched Fortran on Linux. The separate three-block-size regression exercises off-diagonal and endpoint couplings. To reproduce the continuation fixture, link the reference driver with `odepack_aux.o` and `-fopenmp` at c76cb11. [Fortran driver](../reference/upstream/implicit_changes.f90) · [Rust comparison](../crates/grtrans-transfer/tests/implicit_changes.rs)

The companion `reduce_dlsodi` and `reduce_dlsoibt` APIs return an independent session containing the first M active equations and the original history leading dimension. Supply callbacks for the reduced system and, for DLSOIBT, a valid new block partition. A second set of 72 returns repeats the comparison with eight equations reduced to four at the first method switch. All active state components, diagnostics and required work lengths matched on Linux. Run the same Fortran driver with `--reduce` to generate [the reduction fixture](../reference/fixtures/fortran/implicit_reductions.txt).

### Implicit workspace limits

For DLSODI and DLSOIBT, `Lsodi::work_lengths` reports the real and integer words required by the active or pending layout. Call `set_work_lengths` to apply the original LRW and LIW limits. Both drivers return illegal input (ISTATE=−3 in Fortran) if either array is one word short. The limit also applies when changing the order cap, matrix layout or number of active equations. The default Rust session allocates its own storage.

The native comparison covers all eight DLSODI method flags and all four DLSOIBT flags. Across 120 returns the required lengths, 48 one-word-short rejections, accepted step counts, output times and all eight state components matched Fortran on Linux. A Rust regression retries after an unaffordable layout change and compares the result with a copy of the accepted session. Run the implicit continuation reference executable with `--workspace` to regenerate the fixture. [Fortran driver](../reference/upstream/implicit_changes.f90) · [Reference output](../reference/fixtures/fortran/implicit_workspace.txt) · [Rust tests](../crates/grtrans-transfer/tests/implicit_changes.rs)

### ODEPACK Jacobian preparation and linear solves

A direct DPREPJ, DPRJA and DSOLSY comparison checks 36 combinations of analytical and differenced Jacobians, dense, banded and diagonal storage, forward and backward steps and singular matrices. It compares all 189 successful substitutions against the original routine, including each column of the inverse and repeated solves after the step scale changes. When rescaling an existing diagonal makes it singular, DSOLSY records the new scale and retains the part of the diagonal it updated before returning the error. The Rust regression checks this state and the preserved right-hand side. The scaled tolerance for successful substitutions and DPRJA's Jacobian norm is 2×10⁻¹³. [Native driver](../reference/upstream/ode_chord_matrices.f90) · [Rust regression](../crates/grtrans-transfer/src/odepack/chord_reference.rs)

A separate eight-equation reference calls DPREPJI, DPJIBT, DPRJIS and DPRJS, then uses the corresponding substitution routine to solve for every basis vector. For sparse matrices the driver first runs DLSODES or DLSODIS to construct its native packed workspace. The 36 cases cover dense, banded, block and sparse layouts, success, singular matrices, both residual failure codes, a reused sparse Jacobian and a forced refresh. The regression compares 56 preparation results, 240 solution columns, residuals, factorization and evaluation counts, and eight DAINVGS initial-derivative attempts. The scaled numerical tolerance is 2×10⁻¹². To regenerate either fixture, link its driver with the original `odepack_aux.o` and OpenMP, then run it in a writable directory. [Native driver](../reference/upstream/ode_matrix_preparation.f90) · [Rust comparison](../crates/grtrans-transfer/src/odepack/implicit/sparse/matrix_reference.rs)

### Block-tridiagonal systems with DLSOIBT

The standalone `odepack::block` functions accept the original column-major block arrays, including the two extra couplings at the boundaries. `ddecbt` factors in place and reports the first singular block. `dsolbt` reuses the factors for additional right-hand sides. `dslsbt` accepts the packed real and integer work arrays from a Fortran calculation. DLSOIBT uses the same factorization and substitution code.

The reference covers eight nonsingular systems with blocks of order one through four, four systems singular at different block rows, and two invalid dimensions. The regression checks each overwritten or preserved factor entry and every pivot, including partially factored singular matrices. Each solvable system has two right-hand sides, tested with Rust-generated factors and the packed Fortran factors. The regression allows 2×10⁻¹⁴ absolute error for magnitudes up to one and 2×10⁻¹⁴ relative error above one. To regenerate, link the driver against c76cb11’s `odepack_aux.o` with OpenMP and run it in a writable directory. [Native driver](../reference/upstream/ode_block_factors.f90) · [Rust comparison](../crates/grtrans-transfer/tests/ode_block_factors.rs)

Call `grtrans_transfer::odepack::dlsoibt` with the block size and the same residual and mass callbacks as DLSODI. The number of equations must be a multiple of the block size and give at least four blocks. The first and last block rows may couple to their two nearest neighbours. Mass and Jacobian callbacks address all entries using ordinary row and column indices. Numerical differentiation evaluates disjoint columns together; block factorization pivots within each diagonal block.

The [native driver](../reference/upstream/dlsoibt.f90) links with the original `odepack_aux.o` and OpenMP. Its 144 returns cover three block sizes, both endpoint couplings, pivoting, analytic and numerical Jacobians, supplied and computed derivatives, and both time directions for Adams and BDF. States matched exactly on x86-64 Linux. The portable comparison allows 10⁻⁸ absolute state error and requires identical steps, residual evaluations, Jacobian builds and integration orders.

### Sparse explicit systems with DLSODES

Use `grtrans_transfer::odepack::dlsodes` with Adams or BDF and a functional, analytic, numerical or diagonal corrector. For sparse chord iteration, pass column row indices or ask the solver to discover the pattern from Jacobian columns or differences of the RHS. A threshold controls which discovered off-diagonal entries to retain. `System::sparse_jacobian_column` supplies analytic columns. Numerical Jacobians group columns that affect disjoint rows. The session reports nonzeros, groups, numeric factorizations and lower and upper fill counts.

The [DLSODES driver](../reference/upstream/dlsodes.f90) produces 128 returns for all three structure modes on an eight-equation system. Both directions, both methods, functional and diagonal iteration, and reuse of stored Jacobians are covered. States, five integration counters and five sparse statistics matched the Fortran outputs on x86-64 Linux. The regression requires identical counters and allows 10⁻⁸ absolute state error.

The sparse matrix routines also have a [standalone comparison](../reference/upstream/sparse_matrix.f90). Across 36 sparsity patterns, minimum-degree permutations, grouped columns, and symbolic fill counts matched ODRV, JGROUP and CDRV. Solutions for each matrix and its transpose matched the original at the recorded precision. The portable absolute tolerance is 2×10⁻¹⁴. Both drivers link with upstream `odepack_aux.o` and `-fopenmp`. Rust owns the factor storage. The separate ODRV symmetric-storage reordering modes and the full integer-work-array interface of the historical Yale package remain outside this comparison.

### DLSODES sparse continuation

Use `reconfigure_dlsodes` after an accepted step to change the method, the corrector, the supplied sparsity pattern or its discovery mode. On continuation the driver discovers the structure at the accepted mesh state. The separate `reduce_dlsodes::<M>` API retains the first M equations and the original history leading dimension. The last matrix statistics remain available during functional and diagonal phases. Each new matrix structure receives a fresh numeric Jacobian before its first factorization.

Across 84 native returns, seven phases alternate supplied, Jacobian-discovered and difference-discovered patterns, all four correctors and both Adams and BDF. The reduction series starts with eight equations and continues with five and then three. Both directions include repeated target times and critical-time stops. Against unmodified c76cb11, all step counts, orders, nonzero counts and column-group counts matched on Linux. The largest absolute difference across active state components, output time, step sizes and internal time was 1.51×10⁻¹⁰.

The original driver rebuilds the symbolic structure on ISTATE=3 while retaining the timestamp of its previous numeric Jacobian. Its next factorization can take the matrix-reuse path. Across the two problems, 68 of the 84 returns differed in cumulative function, Jacobian or factorization counts. The largest differences were 19 RHS calls, three Jacobians and three factorizations. Forcing a fresh numeric Jacobian after sparse preprocessing in Fortran reproduced all Rust counters. The tests use the original files for trajectories and structural statistics and a compact second fixture for the affected counters.

Link the native driver to the original `odepack_aux.o` with OpenMP and run it without arguments and with `--reduce`. For the counter comparison, apply the single numeric-refresh change to `opkdmain.f`, rebuild and repeat. The correction file records the reduction flag, one-based row number, NFE, NJE and NLU on every line with a changed count. [Fortran driver](../reference/upstream/sparse_changes.f90) · [Reference correction](../reference/upstream/dlsodes-refresh.patch) · [Rust comparison](../crates/grtrans-transfer/tests/dlsodes/continuation.rs)

### Yale sparse matrix ordering

The standalone `grtrans_transfer::odepack::odrv` accepts sparse rows and zero-based indices. Path 1 computes a minimum-degree permutation of the symmetrized structure. Paths 2 and 4 also rearrange a symmetrically stored matrix. Paths 3 and 5 use the caller’s inverse permutation. Paths 4 and 5 put each stored diagonal first. The input matrix can have empty rows and absent diagonals. The error carries the original flag when the path or integer workspace size is rejected.

On three six-row matrices, 1,596 path and workspace combinations matched the pinned routine's status exactly. With sufficient space the comparison checks both permutations, row offsets, column indices and every stored coefficient in all five paths. Regenerate by linking the reference with the Yale routines in `opkda1.f` and running it in a writable directory. It writes `sparse_order.txt`. [Native driver](../reference/upstream/sparse_order.f90) · [Rust regression](../crates/grtrans-transfer/tests/sparse_order.rs)

`SparsePattern::analyze_permuted` accepts separate row and column pivot orders. The resulting symbolic analysis can be reused with new coefficient values, and each factorization supports new right-hand sides and transposed systems. `nroc` reorders each sparse row’s column indices and values together. The original NROC returns `n+k` for a duplicate in row `k`, after reordering the preceding rows.

Seven independent permutation pairs exercised all five CDRV paths. All 245 solution components, the stored coefficient ordering and the symbolic fill counts matched Fortran on x86-64 Linux. The portable solve tolerance is 3×10⁻¹⁴ absolute. This comparison uses ample CDRV workspace. [Native driver](../reference/upstream/sparse_permutations.f90) · [Rust comparison](../crates/grtrans-transfer/tests/sparse_permutations.rs)

The minimum-degree routines determine which variables to eliminate first. On 12 graphs, Rust reproduced all 725 workspace status flags, the forward and inverse permutations and every one of 17,040 integers recorded in the working arrays. The cases include a diagonal matrix, a one-sided path, a star, a cycle, a dense graph and seven asymmetric patterns. The fixture records the graph after initialization and after each of the three elimination phases across 44 pivots. To regenerate, link the driver against c76cb11’s `odepack_aux.o` with OpenMP and run it in a writable directory. [Native driver](../reference/upstream/minimum_degree.f90) · [Phase comparisons](../crates/grtrans-transfer/src/odepack/sparse/order/tests.rs)

The standalone `nsfc` takes row indices ordered by the inverse column permutation and independent capacities for JL and JU. It returns all six native integer arrays with one-based entries so a caller can examine which columns of L or rows of U share storage. The 36 native cases cover missing rows, structural zero pivots and duplicate entries. All 1,545 stored pointers and indices and 644 additional capacity-dependent return flags matched exactly. To regenerate, link the [Fortran driver](../reference/upstream/sparse_symbolic.f90) with the compiled upstream `odepack_aux.o` and OpenMP, then run it in a writable directory. [Regression](../crates/grtrans-transfer/tests/sparse_symbolic.rs)

The standalone `adjlr(n, isp)` reads the one-based IL, IJL, IU and IJU arrays packed into the original integer workspace. It reports the extra space for symbolic LU when a real word and an integer word have equal size (LRAT = 1). Across the 33 successful native NSFC cases, the required adjustment ranged from zero to 24 words, with 16 zero adjustments. The standard double-precision driver uses two integer words per real word. [Native comparison](../crates/grtrans-transfer/tests/sparse_symbolic.rs)

`YaleDriver::new(row_order, column_order)` creates a row-oriented CDRV session with independent permutations. Call `run` with path 5 for symbolic analysis, path 2 for numeric factorization and solution, or path 1 for both steps. Paths 3 and 4 solve an additional right-hand side or the transposed system using the saved factors. The workspace argument counts double-precision words (two integers per word). `excess()` returns native ESP after each call, including negative values when space is short. A symbolic result can be reused after a numeric zero pivot by correcting the values and calling path 2 again.

Eight native matrices cover diagonal, banded, dense and independently permuted structures, empty rows, duplicate entries and a numeric zero pivot. Sweeping workspaces from 0 through 180 words for paths 1 and 5 gave identical flags and ESP in all 2,896 comparisons. Six successive calls on each of four solvable matrices checked reanalysis, refactorization and both solve directions. All 160 returned components matched exactly on Linux. Rust stores its arrays separately and reports the original word budget through the API. The high-level ODEPACK drivers have their own workspace controls. Regenerate the fixture by linking the [native driver](../reference/upstream/yale_driver.f90) with upstream `odepack_aux.o` and OpenMP. [Rust comparison](../crates/grtrans-transfer/tests/yale_driver.rs)

### Sparse implicit systems with DLSODIS

Use `grtrans_transfer::odepack::dlsodis` with the DLSODI residual, mass and optional Jacobian callbacks. `ImplicitSparseSource` selects the structure of the mass matrix and residual Jacobian. The two patterns can both be supplied, both discovered, or the mass pattern can be supplied while the solver discovers the Jacobian. Analytical columns or perturbations of the residual give the four discovery modes. The solver factors the union of the two patterns and reports its sparse statistics.

The [Fortran reference](../reference/upstream/dlsodis.f90) and the DLSODI driver share [one test system](../reference/upstream/implicit_problem.inc). Compile with the include file beside the program and link with c76cb11’s `odepack_aux.o` and OpenMP. All 300 returns matched exactly on x86-64 Linux. The fixture covers five structure modes, analytical and numerical correctors, positive and negative time directions, and both supplied and computed initial derivatives. It includes Adams and BDF with a nonsingular mass matrix and BDF with one algebraic constraint. The regression allows 2×10⁻⁸ absolute state error and requires identical integration and sparse statistics.

### Local error on an accepted step

`OdeSession::local_error()` returns the ACOR error estimate for each equation at the latest accepted mesh point. The implicit, event and Krylov session wrappers expose it through `solver()`. Before the first accepted step the result is `None`. Interpolation and event location within a step retain its estimate. On an equation-count reduction the new session retains the corresponding leading components. ACOR is a local truncation error estimate for one step. Global solution errors and error in a camera observable require a separate reference comparison.

On four decaying components, the pinned Fortran executable and Rust produced the same 896 ACOR components on x86-64 Linux. The 224 solver returns span all nine drivers, both integration directions, one-step and interpolated outputs, repeated targets, critical-time stops and eight root returns. The two automatic-switching drivers also exercise a component with a decay rate of 1200. DLSODI, DLSOIBT and DLSODIS scale the accumulated derivative correction with the proposed next step size, which can change at acceptance. The Rust regression allows 5×10⁻¹² absolute error per component and checks the mesh times, step sizes, orders and step count. To regenerate, link the driver with c76cb11’s `odepack_aux.o` and OpenMP, then run it in a writable directory. [Native ACOR driver](../reference/upstream/ode_local_error.f90) · [Rust regression](../crates/grtrans-transfer/tests/ode_local_error.rs)

### Sparse workspace outputs

`OdeSession::dlsodes_workspace` and `Lsodi::dlsodis_workspace` report the successful preprocessing outputs LENRW, LENIW and LYH. For chord iteration the report includes IPIAN and IPJAN plus every element of IAN and JAN in native order. LYH is a one-based offset in RWORK. The two structure offsets address the integer view starting at RWORK(21), where two native integers occupy one double-precision word. Each IAN range gives the one-based row indices in JAN for a matrix column. Functional and diagonal DLSODES iterations report their work lengths and history offset and have no active sparse structure. The report computes the compressed Yale index lengths on demand. These successful output lengths describe the final layout. Workspace exhaustion during temporary preprocessing needs separate failure comparisons.

The two continuation drivers each exercise 84 returns across seven configurations, in both time directions, at fixed and decreasing equation counts. A further 20 cases cover a scalar problem and a four-equation diagonal matrix, including the extra word ODEPACK assigns when NNZ equals NEQ. All 4,706 reported integers agreed with unmodified c76cb11 on x86-64 Linux. This includes 3,822 column pointers and row indices across 160 returns with an active matrix. To regenerate, link each program with `odepack_aux.o` and OpenMP. Run each continuation program with and without `--reduce`, then run the diagonal program once. [DLSODES driver](../reference/upstream/sparse_changes.f90) · [DLSODIS driver](../reference/upstream/implicit_sparse_changes.f90) · [Diagonal driver](../reference/upstream/sparse_diagonal_workspace.f90) · [Comparison](../crates/grtrans-transfer/tests/support/sparse_workspace.rs)

### DLSODIS sparse continuation

After an accepted step, `Lsodi::reconfigure_dlsodis` rebuilds the sparse matrix for a change of method, pattern or integration Jacobian. `reduce_dlsodis` returns a session containing the first active equations of the accepted history. Use `ImplicitSparseSource::Supplied` for MOSS=0. For MOSS=1 through 4, `ImplicitSparseSource::Driver` follows the native driver's choice of structure discovery. Supply mass columns for modes 3 and 4. An analytical integration Jacobian selects analytical discovery, and a numerical corrector selects residual differences. Callers can also explicitly select a discovery callback or residual differences.

Two reference runs use seven mass and Jacobian structures, Adams and BDF, both time directions, changing order and step limits, and critical-time returns. One run retains eight active equations. The other reduces to five and then three. On Linux all 84 returns matched the original executable for the solution, returned and internal times, step sizes, orders, residual and Jacobian evaluations, nonzeros, column groups and factorization statistics. The portable regression allows 3×10⁻⁸ absolute error on floating-point outputs and requires identical counters.

The reference also records the inputs to the first residual call during each structure discovery. Fortran stores the scaled derivative in the second column of a history array whose leading dimension is the **initial** equation count. After a reduction, DPREPI locates that column using the **current** count. In the reduced run all 46 derivative components passed to discovery differed from the documented column, by up to 0.290. Rust passes the documented column. A Fortran build with that indexing correction passed the same derivative values and reproduced the unmodified build's 42 reduced-run outputs. This test system has a derivative-independent sparsity pattern. A callback whose nonzero pattern depends on that argument can produce different structure and integration results across the two builds.

Link the driver with c76cb11's `odepack_aux.o` and OpenMP. Run it once without arguments and once with `--reduce` to write both return fixtures and both discovery traces. To reproduce the derivative comparison, apply the patch, rebuild the object and rerun the reduced case. [Fortran driver](../reference/upstream/implicit_sparse_changes.f90) · [History-stride patch](../reference/upstream/dprepi-history-stride.patch) · [Rust regression](../crates/grtrans-transfer/tests/dlsodis/continuation.rs)

### Preconditioned Krylov integration with DLSODPK

`KrylovMatrix` exposes the ODEPACK linearized operator at a supplied time and state. It accepts an RHS value, inverse error weights and the product of step size and integration coefficient. `product` applies the unscaled operator. `scaled_product` applies DATV with left, right or two-sided preconditioning. `setup` supports both the ordinary and the Jacobian-reuse callback. `solve` runs IOM, GMRES, either conjugate-gradient variant or the user solve and returns the correction, RHS evaluations and solver counters.

The native fixture calls DSOLPK and repeats each of its 152 cases by calling the underlying iterative routine directly. It checks all five completion flags, callback sides and counts, both Newton early exits, incomplete orthogonalization and partial corrections. All 104 usable corrections are compared component by component with scaled tolerance 5×10⁻¹³. Thirteen direct matrix products and nine setup calls exercise the ordinary, reusable, retry and fatal callback paths. The two Fortran setup routines map either sign of callback failure to a recoverable setup error. Regenerate with `gfortran -ffree-line-length-none -fopenmp ode_krylov_operators.f90 /path/to/odepack_aux.o -o operators` and run the executable in a writable directory. [Native driver](../reference/upstream/ode_krylov_operators.f90) · [Rust comparison](../crates/grtrans-transfer/tests/ode_krylov_operators.rs)

`grtrans_transfer::odepack::Lsodpk` accepts a `KrylovSystem` with optional preconditioner setup and solve callbacks. Select Adams or BDF and a corrector in `KrylovOptions`. SPIOM and GMRES support left, right or two-sided preconditioning and truncated orthogonalization. Both conjugate-gradient variants and a user-supplied linear solve are also available. The solver evaluates Jacobian-vector products from the RHS. The options include the maximum Krylov dimension and the linear convergence tolerance.

The [Fortran reference](../reference/upstream/dlsodpk.f90) links against c76cb11’s `odepack_aux.o`; keep [its include file](../reference/upstream/krylov_problem.inc) beside the source. A four-component coupled system gives 168 outputs across both time directions, all six correctors and their preconditioning configurations. The x86-64 Linux comparison matched every recorded state and all ten integration and Krylov counters. The regression requires identical counts and permits 10⁻⁸ absolute state error.

### Krylov method changes

Call `Lsodpk::reconfigure` or `Lsodkr::reconfigure` after an accepted step to change Adams/BDF, the Krylov corrector, preconditioning side, linear subspace dimensions, order cap and step controls. Configurations must fit any workspace limits already set. The event-capable driver retains its root history.

The reference advances a four-equation decay system and a stiff relaxation system in both time directions. Seven phases change methods and revisit the previous output time before taking the next step. The decay case includes critical-time stops. Across 168 returns, the solution, step sizes, orders, workspace lengths, evaluation counts and iteration diagnostics matched unmodified Fortran exactly on Linux in 164 returns. The stiff DLSODKR case exercises the automatic switch into Newton iteration. On four returns after switching to a functional-only method, the original retained the Newton flag and entered the linear solver with MITER=0. That selector falls through to the incomplete orthogonalization solver although the driver has allocated zero Krylov words. Rust selects functional iteration when requested. The largest state difference from the unmodified run was 8.99×10⁻⁵ and the largest difference in cumulative steps was 163. Clearing the retained flag in Fortran made all four returns match Rust exactly.

Link the reference program with the pinned `odepack_aux.o` and OpenMP. Run once without arguments and once with `--stiff`. Apply the one-line change to `opkdmain.f`, rebuild the object and repeat the stiff run. The correction fixture contains the four changed output lines with their one-based row numbers. [Native driver](../reference/upstream/krylov_changes.f90) · [Reference correction](../reference/upstream/krylov-functional-change.patch) · [Rust comparison](../crates/grtrans-transfer/tests/krylov_workspace.rs)

### Reducing the Krylov equation count

After a successful step or reported root, `Lsodpk::reduce::<M>` and `Lsodkr::reduce::<M>` return an independent session containing the first M equations and their accepted history. Supply the callback for the reduced system, its method and its preconditioner settings. The original history leading dimension still determines history storage. The reduced session retains its solver counters, workspace limits and, for DLSODKR, event search state.

The native driver advances four equations, reduces to three and then one, and changes the integration method and corrector at both reductions. It runs decay and stiff relaxation problems in both directions. DLSODKR makes both changes immediately after reporting a root. All 48 returns agreed exactly with unmodified Fortran on Linux for output time, active components, step sizes, mesh time, orders, workspace lengths, event flags and evaluation and iteration counters. The comparison uses a portable absolute tolerance of 2×10⁻⁸ for floating-point fields. Compile the Krylov method-change reference program as above and run it with `--reduce`. [Native output](../reference/fixtures/fortran/krylov_reductions.txt) · [Rust comparison](../crates/grtrans-transfer/tests/krylov_workspace/reductions.rs)

### Krylov workspace limits

Both Krylov drivers expose `work_lengths((lwp, liwp))` for the real and integer word counts in IWORK(17:18). The pair supplies the size of the caller’s preconditioner scratch arrays. Functional iteration ignores that pair. DLSODKR includes three words per event function. `set_work_lengths(lrw, liw, (lwp, liwp))` applies optional bounds and returns `InvalidInput` (ISTATE=−3) if either array is undersized. Changes to order limits and the number of event functions also recheck the bounds.

Across 192 initial calls, both required sizes, all 96 rejections for one-word-short arrays, times and four-component states matched Fortran on Linux. Cases use Adams and BDF, all six correctors, two Krylov subspace sizes and orthogonalization windows, zero or two events, and zero or nonzero preconditioner storage. A Rust regression also checks recovery when growing an event set exceeds a previously accepted budget. To regenerate, link the reference with `odepack_aux.o` and `-fopenmp` at c76cb11. [Fortran driver](../reference/upstream/krylov_workspace.f90) · [Rust comparisons](../crates/grtrans-transfer/tests/krylov_workspace.rs)

### Krylov integration with event detection

DLSODKR estimates its first step with `dlhin`. The standalone Rust routine takes a right-hand-side callback, the starting derivative, inverse error weights, scalar or per-equation absolute tolerances, and the caller’s roundoff. It returns the signed step and the number of trial evaluations. The native driver exercises all four Fortran tolerance modes, both time directions and all iteration counts from zero to four. Of 160 cases, 40 reject output times too close to the start and 36 return the geometric mean of the crossed step bounds without evaluating the derivative. The regression compares every trial time, trial state and successful step with relative tolerance 3×10⁻¹³ and checks every return code and call count. To regenerate, link the driver with c76cb11’s `odepack_aux.o` and OpenMP, then run it in a writable directory. [Native driver](../reference/upstream/ode_initial_step.f90) · [Rust test](../crates/grtrans-transfer/tests/ode_initial_step.rs)

`grtrans_transfer::odepack::Lsodkr` starts with functional iteration, switches to Newton iteration when convergence fails, and can switch back when the estimated stiffness falls. Its event interface returns the interpolated state and a flag for each event. The preconditioner setup callback receives the original Jacobian reuse decision.

The reference integrates a two-component relaxation problem whose stiffness drops during the run. It covers all six correctors, Adams and BDF, both directions, automatic and prescribed initial steps, an initial zero, two time crossings and a state crossing. Four additional returns use a critical time and zero registered events. With zero events the original retains an unrelated event count in its common block, so the fixture records zero actual evaluations. Across all 292 returns, every time, state, event flag and defined counter matched on x86-64 Linux. The regression permits 10⁻⁸ absolute time or state error and checks counts exactly. To regenerate, link the driver with the original `odepack_aux.o` and OpenMP. [Fortran reference](../reference/upstream/dlsodkr.f90) · [Rust comparison](../crates/grtrans-transfer/tests/dlsodkr.rs)

## Driver, IO, bindings

| Upstream | Rust item | Status | Notes |
| --- | --- | --- | --- |
| `grtrans_driver.f90` | `grtrans::driver` | tested on single-point and integrated rays | Single-point and integrated paths include the seven and nineteen optional camera channels, respectively. The formatted [geodesic debug dump](#geodesic-debug-dump) includes 64 records for a valid ray. |
| `pgrtrans.f90` time loop and `initialize_geo_tabs` | `grtrans::run` | tested on analytic and file-backed time series | `nt`, `dt` and `nload` tested on both analytic hotspots. HARM, HARM3D, 2D KORAL, KORAL3D, IHARM, MB09, HARMPI and THICKDISK roll a snapshot window and select a past dump for each ray sample. |
| `read_inputs.f90` | `grtrans::inputs` | tested | All 84 fields in the six groups, including numeric sections and character substrings. [Comparison](#fortran-input-decks) |
| FITS output (`camera.f90` `kwrite_raytrace_camera`, cflag=1) | `grtrans::fits::write_fits` | done | dependency-free writer (2880-byte blocks, big-endian f32); primary + one IMAGE extension per frequency, NX/NY/NU at positional cards 6/7/8 as the upstream Python reader assumes. Validated with astropy + the upstream reader logic on THINDISK (1.14e-7, ab exact) and a structural round-trip test |
| plain binary output | `grtrans::run::write_binary` | tested | Four-byte little-endian record markers. The CLI writes NX, NY and observing frequency as three single-precision key records per camera. The THINDISK regression reads all 25 frequencies. |
| `grtrans.f90`/`grtrans_program.f90` | `grtrans` CLI | tested | `files.in` entry, FITS and binary output |
| `pgrtrans.f90` | `grtrans-python` | tested | PyO3 image and single-ray functions plus the original pgrtrans camera signature. File-backed models have the limits listed above. [Reference case](#python-camera-entry-points) |

## Intentional omissions (n/a)

| Upstream | Reason |
| --- | --- |
| `pgriter.py`, `pgrface.py`, `ppslave.py`, `commit_grtrans.py` | cluster/local workflow scripts |
| development Python scripts | superseded by the Rust test harness |

### Ray diagnostic channels

With `extra=1`, each frequency and pixel contains the requested Stokes values followed by the quantities below. The Python array's second dimension and the binary record's channel count include the extras. The FITS header keeps the requested `NVALS` and sets `EXTRA=1`.

| Extra channels (one-based) | Quantity, in output order |
|---|---|
| Single point, 1–7 | sin(2ξ), sin(2ψ), emission-angle cosine from polarization transport, magnetic-field pitch angle (radians), comoving emission-angle cosine, cos(2ξ), cos(2ψ) |
| Integrated, 1–6 | Optical depths for absorption I, Q, U, V and Faraday coefficients Q, V. Fortran integrates the absolute coefficient in each case. |
| Integrated, 7–14 | Emissivity-weighted radius, polar angle, azimuth, electron density, temperature, magnetic field, pressure ratio `2p/B²` and hemisphere sign. Weights include attenuation. |
| Integrated, 15–19 | Radius, polar angle, Faraday Q and V depths, and hemisphere sign weighted by the stepwise change in √(I²+Q²), as in the upstream driver. |

A ray with no emission returns zeros. For an emitting ray, a zero weight denominator or a missing plasma quantity gives NaN. Scalar transfer has zero polarized depths where the Fortran diagnostic indexes outside the coefficient array.

The reference CLI cases use the shipped THINDISK deck (2×2 single-point rays, two frequencies) and SARIAF deck (3×3 rays, 200 steps, four Stokes values and DELO). The largest normalized absolute error across the extra channels was 2.8e-8 and 4.2e-8 respectively. Each channel is compared across all pixels in [the regression test](../crates/grtrans/tests/ray_diagnostics.rs).

### Polarized disk atmosphere tables

BBPOL uses Chandrasekhar table XXIV for the angular intensity and fractional linear polarization of a scattering atmosphere. Both the CLI and Python camera look for `ch24_vals.txt` in the working directory and read it once per calculation. When that file is absent, Rust uses the distributed table embedded in the library. An unreadable or malformed local file gives an input error. Library callers can explicitly load a `ChandraTableF32` and interpolate it or pass it to `Emis::calc_emissivity_with_table`.

The first record contains the number of knots. The next three list-directed arrays give the viewing cosine, intensity and fractional polarization, respectively. Each array begins on a new record and may continue across lines. The original default-real interpolation accepts ascending or descending cosines. Supply at least two distinct knots in strictly monotone order. Outside their range Rust extends the nearest interval linearly, while upstream indexes outside the table.

Two synthetic tables with different intensities and polarization fractions were run through the pinned executable on a 3×3 THINDISK camera at two frequencies. Across all 144 Stokes values, the maximum difference divided by `max(1, |reference|)` was 1.22×10⁻⁷ on Linux. The installed-wheel test replaces the file between calls and then removes it to check that the next run restores the embedded table. Regenerate with `python reference/upstream/chandra_camera.py --grtrans /path/to/grtrans` using NumPy and Astropy. [Native fixture generator](../reference/upstream/chandra_camera.py) · [Camera regression](../tests/python/test_chandra_table.py)

### Public Kerr ray diagnostic

The original public suite checks the geometry and polarization at pixel 6258 of its 100×100 thin-disk camera. From the repository root, run:

```sh
mkdir -p kerr-results
cargo run --release -p grtrans --example kerr_diagnostic -- reference/fixtures/thindisk/inputs.in kerr-results
```

`test_kerr.out` contains the seven header values and 36 records covering position, turning counts, photon momentum, fluid velocity, magnetic field, redshift, polarization angles and comoving-frame vectors. `unit_test_kerr.out` gives the maximum absolute difference between two polarization prescriptions, the deviation of the squared double-angle components from unity, the photon null-norm residual, the spatial polarization–momentum inner product and the imaginary Walker–Penrose constant residual.

On Linux, all 48 values in the two files for the public surface case agreed with Fortran within 8.3×10⁻¹⁴ using `abs(Rust − Fortran) / max(1, abs(Fortran))`. Both implementations gave 0.003675 for the first residual (upstream limit 0.01) and less than 10⁻⁶ for each of the other four. An additional 16-sample volume ray compares 588 values. Its largest scaled difference was 2.15×10⁻⁷. The thin-disk acceptance thresholds apply to the surface case.

To regenerate both fixtures, run `python3 reference/upstream/public_kerr.py --upstream /path/to/built/grtrans`. The [surface caller patch](../reference/upstream/test-kerr-signature.patch) supplies the missing final fluid argument, `sigcut`. The [additional volume patch](../reference/upstream/test-kerr-volume.patch) repeats each ray’s single screen coordinates and Carter constant along its samples. At the pinned revision the original volume expressions combine length-one and length-sixteen arrays, which Fortran requires to have matching shapes. The Rust comparison checks every output record and all five residuals. [Example and regression](../crates/grtrans/examples/kerr_diagnostic.rs) · [Fixture generator](../reference/upstream/public_kerr.py)

### Public fluid plane diagnostics

The `fluid_plane` example reproduces the HARM and FFJET programs called by the upstream `unit_tests_public.py`. Build with `cargo build --release -p grtrans --example fluid_plane`. In the directory containing the simulation dump and its model namelist, run the built `fluid_plane harm` or `fluid_plane ffjet`. Optional second and third arguments select the namelist and an existing output directory. A HARM namelist for the distributed dump is `&harm dfile='dump', hfile='dump040', indf=40, nt=1 /`. The FFJET namelist is `&ffjet dfile='m87bl09rfp10xi5a998fluidvars.bin' /`.

Each `test_<model>.out` contains the point count and spin, two flattened coordinate arrays, density, pressure and magnetic four-vector norm squared. Radius varies fastest. Each `unit_test_<model>.out` contains minimum density, maximum four-velocity normalization error and maximum absolute magnetic-field/velocity inner product. HARM uses a linear radius-height grid and FFJET uses a logarithmic grid, as in the originals.

On the distributed inputs, all five output fields at all 16,384 points per model were compared. The maximum absolute difference divided by the peak magnitude of the corresponding native field was 3.11×10⁻⁶ for HARM and 1.81×10⁻⁶ for FFJET. FFJET pressure was identically zero in both. Both models also pass the upstream summary limits. For FFJET the maximum normalization error is 0.08521 in Rust and 0.08507 in Fortran, against the upstream limit of 0.1.

The comparison script links the unmodified public programs to compiled upstream objects and checks the complete files. Use `python3 reference/upstream/compare_fluid_planes.py --upstream /path/to/built/grtrans --rust /path/to/fluid_plane`. Add `--samples reference/fixtures/fortran/fluid_planes.txt` to regenerate the extrema, sampled points and summaries checked by the Rust tests. [Complete comparison](../reference/upstream/compare_fluid_planes.py) · [Example and regression](../crates/grtrans/examples/fluid_plane.rs)

The same example accepts `fluid_plane hotspot`. It writes `test_hotspot.out` (10 radii, 50 azimuths and 20 times) and `unit_test_hotspot.out`. The original public program predates the current module signature. The [caller patch](../reference/upstream/test-hotspot-signature.patch) passes the required photon array and converts the module's double-precision density back to the original file precision. The poloidal field used by the public test is independent of the photon direction. Across all 31,000 field values on Linux, the largest absolute difference from Fortran's printed values was 5.0×10⁻⁶. Use `--hotspot-samples` with the comparison script to regenerate the compact reference.

The core hotspot model supports field selectors −3 through +3. Negative selectors keep the rotating density pattern and suppress the plasma's orbital angular velocity wherever a stationary four-velocity is defined. A separate test supplies photon directions for both signs of the polarization-vector mode. The 364 compared components agreed within 8.62×10⁻¹⁵ after scaling by `max(1, |reference|)`. [Native field probe](../reference/upstream/hotspot_signed_fields.f90) · [Rust comparison](../crates/grtrans-physics/tests/hotspot_signed.rs)

### HARM3D snapshot

Set `fname='HARM3D'`, `fhfile` to the 15-value formatted header, and `fdfile` to the snapshot prefix. For `findf=40` the reader looks for `<prefix>040.bin` first and opens `<prefix>040` if the binary file is absent. A newline-terminated ASCII header precedes 35 little-endian float32 values per cell, ordered with azimuth varying fastest. The model interpolates density, pressure, LNRF velocities and Boyer–Lindquist field components on the three-dimensional grid and applies the upstream electron temperature and magnetization prescriptions.

The [Python comparison](../tests/python/test_harm3d.py) generates a 12×8×6 grid with inflow, rotation and an azimuth-dependent magnetic field. To regenerate the reference arrays with the original executable, run its `write_snapshot` helper in the working directory and start from `reference/fixtures/harm/inputs.in`. Set `fname='HARM3D'`, `fhfile='header'`, `fdfile='dump'`, `findf=40`, `nt=fnt=nload=1`, `nn=4,4,90`, `i2=16`, `gridvals=4,14,4,14`, `cflag=1` and `iname='delo'`. Run one image with `ename='RHO', nvals=1` and another with `ename='POLSYNCHTH', nvals=4`. Generate the snapshot again with `field_scale=30` and use `ename='POLSYNCHPL', nvals=4` to exercise the magnetized nonthermal population. The comparison uses every pixel in the first FITS extension. Production simulation data remains unverified.

### HARM3D formatted snapshot

The extensionless dump starts with a 15-field header. Its first value is simulation time. Each subsequent Fortran list-directed read consumes one azimuth slab of 35-column cells. A slab can span lines. The first six columns give the computational coordinates followed by physical radius, polar angle and azimuth. Density and internal energy occupy columns 10 and 11, four-velocity occupies 20–23, and the magnetic four-vector occupies 28–31. The reader uses the supplied physical radius and polar angle in the vector transformations. If a binary dump is present, an error reading it is reported to the caller.

The reference uses a 12×8×6 volume with physical coordinates perturbed independently of the computational grid, comma-separated fields and Fortran `D` exponents. On a 4×4 camera, the sum of absolute differences divided by the sum of absolute Fortran values was 4.83×10⁻⁹ for density and at most 8.57×10⁻⁸ for thermal Stokes I, Q, U and V. With a rolling two-snapshot window, three observer frames and light-travel-time look-back, the largest errors were 1.25×10⁻⁸ for density and 1.03×10⁻⁷ per Stokes component. [Python regression](../tests/python/test_harm3d.py) · [Single snapshot](../reference/fixtures/fortran/harm3d_formatted.txt) · [Three frames](../reference/fixtures/fortran/harm3d_formatted_series.txt)

To regenerate the arrays, apply the [formatted-mode patch](../reference/upstream/harm3d-formatted.patch) to `c76cb11` with `patch -p1` before the usual compiler compatibility fixes. Upstream hardcodes binary mode. The patch selects the existing formatted branch and removes one access through an uninitialized column index in an unused metric-determinant array. Build the standalone executable and run `python reference/upstream/harm3d_formatted.py --grtrans /path/to/grtrans`. For the three-frame case, also apply the [velocity-history and slice corrections](../reference/upstream/harm3d-series.patch) before building and pass `--series` to the script. [Regeneration script](../reference/upstream/harm3d_formatted.py)

### HARM3D standalone grid and header

The camera reads the 15-field Chris White header. The standalone `GridHeader::read` also supports the alternate column layout in `read_harm3d_data_header(nhead)`. In the 29-field reference, spin and adiabatic index occupy columns 13 and 14 and the grid parameter occupies column 28. The reader accepts continued lines, repeated values, commas and Fortran exponent syntax.

The standalone `harm3d::read_grid` takes the dimensions and byte order. The grid file contains three sequential records, one array of float32 coordinates per record with one entry per cell. The camera reads coordinates embedded in its dump. In a six-cell example, all 18 values matched GNU Fortran in little-endian, big-endian and chained-subrecord files. The second record contains one extra float, which the native reader discards. The regression also covers the linear polar map and the modified Kerr–Schild four-vector transformation. [Rust comparison](../crates/grtrans-physics/tests/harm3d_grid.rs) · [Native driver](../reference/upstream/harm3d_grid.f90)

To regenerate, link the driver against the pinned HARM3D, Kerr, four-vector, math, constants and interpolation objects. Run it in separate directories with `GFORTRAN_CONVERT_UNIT=little_endian` and `big_endian`. Repeat the little-endian run with the driver compiled using `-fmax-subrecord-length=13`. Each run writes `harm3d_grid.txt`. Save the common numeric rows once and label the three hexadecimal `bytes` rows `le`, `be` and `sub`.

### Standalone HARM3D snapshot readback

`harm3d::read_binary_primitives` reads the six stored grid fields, density, energy and both grid-basis four-vectors after the binary file’s newline-terminated header. Supply the dimensions and byte order explicitly. `BinaryCell::to_snapshot` converts the vectors to Boyer–Lindquist coordinates and assigns their local metric. Like the Fortran model, this step computes binary radius and polar angle from the first two grid coordinates. The formatted reader, `read_formatted_snapshot`, instead uses all six supplied coordinates and returns the timestamp from the header. The transformed outputs in both formats use the original single-precision energy floor widened to double. The camera shares these decoding and conversion routines and reads little-endian binary files.

The native driver generates a 2×2×48 snapshot for each layout. The regression samples twelve positions including the two ends and slab boundaries, tests energies above and below the floor and verifies how many binary bytes the reader consumes. Across 1,681 comparisons, the 384 raw binary fields, all densities, energies and the formatted timestamp matched exactly. On Linux the largest binary differences scaled by `max(1, |reference|)` were 9.39×10⁻⁸ in position, 1.17×10⁻⁷ in vector components and 3.04×10⁻⁷ in metric components. For formatted input the positions and vector components matched exactly and the largest scaled metric difference was 1.75×10⁻⁷.

Link the native driver with the HARM3D and support objects listed above. For the binary variant run it with the argument `binary` under both `GFORTRAN_CONVERT_UNIT=little_endian` and `big_endian`. The resulting `harm3d_snapshot_binary.txt` files should match. For formatted input, rebuild with the existing formatted-reader patch and run with the argument `formatted`. The binary Fortran routine leaves the time argument undefined, so its time is excluded from the fixture. [Native driver](../reference/upstream/harm3d_snapshot.f90) · [Formatted-reader patch](../reference/upstream/harm3d-formatted.patch) · [Rust regression](../crates/grtrans-physics/tests/harm3d_snapshot.rs)

### HARM3D time series

Set `nt` to the number of observer frames and `dt` to their separation in gravitational time units. `fnt` controls how many consecutive numbered dumps are available to a ray. For example, `findf=40, fnt=3` initially loads dumps 040, 039 and 038. With one dump in memory the upstream cadence is 20 time units. Larger windows use the difference between the two newest timestamps when at least two dumps are loaded together. Both implementations select a single past dump per ray sample and interpolate its fluid variables in space. Fractional observer steps accumulate until the window advances.

The binary branch of `fluid_model_harm3d.f90` at `c76cb11` leaves the snapshot time unassigned. Its rolling update also omits the time component of the four-velocity and copies one fewer cell than the destination slice. Rust reads the first field of each dump's own ASCII header and retains complete snapshots. On the two-snapshot camera below, applying only the timestamp fix in Fortran changed an individual Stokes channel by up to 0.37% compared with retaining complete velocities. The [reference patch](../reference/upstream/harm3d-series.patch) makes all three changes explicit.

| Dumps in memory (`fnt`) | Observer step (`dt`) | `nload` | Fortran comparison | Density error | Largest Stokes error |
|---:|---:|---:|---|---:|---:|
| 1 | 10 | 1 | Original executable, fractional steps | 9.7e-9 | 7.2e-7 |
| 2 | 20 | 2 | Patched executable, overlapping windows and travel-time offsets | 3.2e-8 | 7.3e-7 |
| 3 | 60 | 1 | Patched executable, whole window replaced | 3.3e-8 | 8.0e-7 |

Each entry is the maximum across three observer frames. For each frame and channel the error is the sum of absolute pixel differences divided by the sum of absolute reference pixels.

To reproduce the comparison, generate dumps 038 through 046 using `write_snapshot(directory, index=i, evolving=True)` in [the Python test](../tests/python/test_harm3d.py). Use the single-snapshot camera above with `nt=3` and the row's `fnt`, `dt` and `nload`. Run `RHO` with one channel and `POLSYNCHTH` with four. For the last two rows apply the reference patch to a separate checkout of `c76cb11` and rebuild the executable. The fixture columns are density, I, Q, U and V, with pixels grouped by observer frame. These generated grids exercise changes in density, internal energy, radial inflow, rotation and the magnetic field, including the time component required by four-velocity normalization.

### Axisymmetric KORAL

Set `fname='KORAL'` or `'KORALNTH'`, `fhfile` to the formatted header and `fdfile` to the dump prefix. For `findf=40` the first filename is `<prefix>040`. Each dump starts with its own header. The ten fields are time, radial and polar dimensions, spin, black-hole mass, radial offset, and the four MKS3 polar-map parameters. Set `gmin < 0` to use the file's electron temperature. The alternative upstream prescription needs a proton temperature that the 2D reader leaves undefined. Production simulation files still need independent validation.

Each formatted cell occupies one line, with the polar coordinate varying fastest. The thermal layout has 38 columns. The binned layout includes a second header with the bin count and lower and upper Lorentz factors. The spectrum starts at column 43 (one-based), giving 42 fixed columns plus the bins. Upstream reads one fewer column than it subsequently accesses. The [comparison patch](../reference/upstream/koral-series.patch) corrects that width and retains the complete density, magnetic field, electron bins and four-velocity when the time window rolls. The reader clamps samples beyond the last radius to the boundary cell. It follows upstream's asymmetric polar mask for the binned population. A polarized camera crossing the masked region returned NaNs in both executables. The finite comparison below uses near-equatorial rays.

| Emission | Single snapshot | Three observer frames, two snapshots in memory |
|---|---:|---:|
| Density (`RHO`) | 1.8e-8 | 2.5e-8 |
| Thermal polarized synchrotron (`POLSYNCHTH`), largest Stokes error | 1.2e-6 | 1.8e-6 |
| Binned synchrotron (`BINS`) | Identical float32 pixels | 2.0e-8 |
| Thermal plus binned synchrotron (`HYBRIDTHBINS`) | 1.1e-7 | 9.5e-8 |

Each number bounds the sum of absolute pixel differences divided by the sum of absolute reference pixels for an individual frame and channel. The two single-snapshot thermal-model runs used the original executable. Binned runs and rolling windows used the patched executable. The separate [coefficient driver](../reference/fortran/test_binned.f90) uses unchanged Fortran emission and bin-spacing routines. Across eight cases its largest relative difference in a nonzero coefficient was below 4.5e-16. A zero field returns zero coefficients. Rust also uses this limit at exactly zero pitch.

To regenerate the image references, use the [test grid generator](../tests/python/test_koral.py) for dump indices 39 through 42 with `binned=False` or `True`. Start from `reference/fixtures/harm/inputs.in`. Set the two paths as above, `findf=40`, `gmin=-1`, `ftscl=1.5`, `fscalefac=2`, `nload=1`, `dt=20`, `iname='delo'`, `nn=4,4,90`, `i2=16`, `gridvals=6,12,-1,1`, `mumin=mumax=0.12` and `cflag=1`. Run with `nt=fnt=1` or `nt=3, fnt=2`. For KORAL use `RHO` and `POLSYNCHTH` with one and four channels respectively. For KORALNTH use `BINS` and `HYBRIDTHBINS` with one channel. Fixture rows run by frame then pixel, with columns in the emission order of this table.

### Geodesic debug dump

Set `debug=1` in the input namelist or Python `run_image` call. GRTRANS writes `geodebug.out` in the working directory. To inspect a particular pixel, set `i1=i2` to its one-based index. For a camera range, Rust writes the last selected pixel at the final inclination, observer time, accretion rate and frequency. This makes the result deterministic with multiple threads and avoids the original driver's concurrent writes to one Fortran unit.

A valid ray has 64 whitespace-separated records in the order expected by the [upstream reader](https://github.com/jadexter/grtrans/blob/c76cb11/read_geodebug_file.py). They include the geodesic, fluid and comoving-frame quantities, rotated transfer coefficients, optical depth, Stokes history, polarization basis and intensity normalization. The projected basis record concatenates all radial components, then all polar and azimuthal components. Rays without a valid path retain only the header and geometry. Missing plasma quantities are NaN. Absent polarized coefficients and Stokes channels are zero for scalar transfer, and an unintegrated optical depth is zero.

The original header writes `fac` before it is calculated. Rust records the computed normalization in both the header and final record. The alternate redshift (`g2`) in the original dump passes four one-element ray constants to a vector calculation over all ray samples. Rust uses the same constants at every sample. The [reference patch](../reference/upstream/geodebug.patch) broadcasts these constants and sets the unassigned header field to zero.

The [CLI regression](../crates/grtrans/tests/geodebug.rs) checks all 64 records against a SARIAF ray with 39 samples. For the temporal component of the comoving magnetic field, a near-zero projection, the maximum absolute difference was 4.8e-7 gauss. For the other sampled rows the largest sum of absolute differences divided by the sum of absolute reference values was 1.7e-7, with exact equality on zero rows. The upstream Python reader also opened an FFJET dump with 454 samples. With the earlier exponential substitute the Stokes histories differed by up to 8.3e-4 on that ray.

To reproduce the SARIAF fixture, apply the debug reference patch to `c76cb11`, rebuild, run one OpenMP thread, and use `reference/fixtures/sariaf/inputs.in` with `nn=3,3,35`, `i1=i2=3`, `nvals=4`, `iname='delo'` and `debug=1`. The checked-in fixture stores 12 significant digits.

### KORAL polar coordinate transforms

A parsed KORAL or KORAL3D header gives access to the same coordinate methods used by the camera. Call `header.grid.polar_angle(x2, radius)` for the Boyer–Lindquist angle in radians and `header.grid.polar_coordinate(theta, radius)` for its inverse. Supply the physical radius and the header's polar map parameters. When both polar coefficients are 0.5 the map collapses to one angle and its inverse is singular.

The native driver evaluates both original modules at twelve points for six sets of header parameters, including both poles, the equator, positive, zero and negative radial exponents and the collapsed map. Across 432 results, 384 were finite and 48 singular inverses matched the original infinity signs. All forward angles were exact on x86-64 Linux. The largest absolute differences were 1.05×10⁻⁷ for the inverse and 5.97×10⁻⁸ for the inverse of the computed angle. The regression allows `1e-6` for finite values. Link the native driver against both KORAL objects, the four-vector, Kerr, interpolation, constants and math objects with OpenMP to regenerate the fixture. [Original driver](../reference/upstream/koral_coordinates.f90) · [Fixture](../reference/fixtures/fortran/koral_coordinates.txt) · [Rust regression](../crates/grtrans-physics/tests/koral_coordinates.rs)

### KORAL snapshot headers

`grtrans_physics::models::koral::Header::read` reads the snapshot time and grid metadata from either the 10-field axisymmetric or the 11-field volume header. Select the geometry and whether to read the second record, which holds the number of electron bins and their lower and upper Lorentz factors. Reading a header leaves the stream at the first cell. Both the camera’s separate header file and each dump use this reader. The upstream 3D camera uses the thermal configuration.

Four comparisons cover both layouts with and without the second record. All grid dimensions, spin, radial offset, polar mapping parameters and electron-bin metadata matched the native readers. The test headers use line continuations, comma separators, repeated fields and D exponents. The long-format KORAL3D camera regression also uses wrapped headers in a three-frame run. To reproduce the fixture, link the reference program with the pinned GRTRANS library and run it in an empty directory. The program writes `koral_headers.txt`. [Fortran driver](../reference/upstream/koral_headers.f90) · [Rust comparison](../crates/grtrans-physics/tests/koral_headers.rs)

### Standalone KORAL dump arrays

`RawDump::read` reads unscaled KORAL data in the original cell order. Choose an axisymmetric, short-volume or long-volume layout and whether the dump has electron bins. Each cell exposes simulation and Boyer–Lindquist coordinates, density, electron temperature, velocity and magnetic four-vectors. Volume cells also include azimuths and the additional thermodynamic field. Velocity, magnetic field, density, temperature and bins keep their double precision. The coordinate arrays follow the original single-precision module variables. Each polar column is a Fortran list-directed record and can span physical lines or pack several cells together.

Five generated files cover thermal and binned 2D dumps, short thermal volumes and long volumes with and without bins. All 1,176 returned values compared in the test matched on Linux, including every cell of the three-bin volume. The thermal 2D file independently matched the unmodified reader. For the other formats the reference driver controls the hardcoded 3D layout selector. Both upstream binned readers allocate one column too few for the bins starting at column 43. The reference allocates 42 plus the number of bins. The short 3D reader also uses an uninitialized index for a local metric determinant, which the reference sets to zero. The public 3D camera still selects thermal data. The raw-reader comparison covers generated data. Sampling these bins is tested separately below.

Apply the raw-reader patch to c76cb11, build the Fortran library and link the driver with it. Run the driver in a scratch directory to produce `koral_dumps.txt`. [Reference adjustments](../reference/upstream/koral-raw.patch) · [Fortran driver](../reference/upstream/koral_dumps.f90) · [Rust comparison](../crates/grtrans-physics/tests/koral_dumps.rs)

### Standalone KORAL3D electron sampling

Use `load_koral3d_binned_series` with the original long-format volumes and the electron-bin header, then call `initialize_fluid_model` and `get_fluid_vars`. The fixed 3D camera selectors use thermal volumes. Upstream’s standalone initializer accepts `doingnth=.true.` and stores the scaled bin densities. Its sampler takes the bin values on the lower azimuth plane and interpolates in radius and polar angle. The thermal fields interpolate across azimuth as well. The original lower polar cutoff applies to the bins, while the upper polar cutoff applies only to the thermal fields. At the inner boundary, upstream applies its radial taper after imposing the temperature floor.

The reference compares two 4×8×4 snapshots containing three electron bins. Twelve points exercise radial interpolation, multiple azimuth planes, bin scaling, old and new snapshots, both polar cuts and the inner boundary. Across 420 values (fluid quantities, bins, velocity and magnetic four-vectors and their metrics), the largest difference divided by max(1, |Fortran value|) was 1.04×10⁻⁷ on Linux. Bin count and both Lorentz-factor bounds matched exactly. To regenerate, build the library with the same [raw-reader corrections](../reference/upstream/koral-raw.patch) and link the [sampling driver](../reference/upstream/koral_volume_electrons.f90). The reference volume module was also run with array bounds checking. [Rust comparison](../crates/grtrans-physics/tests/koral_volume_electrons.rs)

### Fluid samples across simulation dumps

The camera-facing public sampler and the direct model routines returned identical records from the corrected native executable in all eight cases. Rust reads the same generated input dumps and samples eight spacetime positions at five observer times. The integer snapshot index progresses through 40, 40, 41, 43 and 46 with two resident dumps. The native driver checks field and coordinate extents, allocation of electron entropy when requested, and release after unloading. Cell values change between dumps. These inputs exercise interpolation within the simulated volume. Production datasets remain outside this comparison.

| Input | Variants | Values compared |
| --- | --- | ---: |
| HARM3D | Binary evolving snapshots | 840 |
| MB09 | Sequential-record grid and dumps | 840 |
| THICKDISK | Native grid and MB09-style coordinate grid | 1,680 |
| IHARM | MKS and MMKS, each with and without electron heating | 3,600 |

The regression compares density, pressure, field magnitude, four-velocity, magnetic four-vector and ten independent Kerr metric components. IHARM also returns its equation-of-state gamma and, for heated dumps, electron entropy. The largest absolute difference divided by `max(1, abs(reference))` across all 6,960 values was 2.14×10⁻⁷ on x86-64 Linux. The test prints separate maxima for the fluid values and for the combined comparison. [Native sampler](../reference/upstream/grmhd_window.F90) · [Rust regression](../crates/grtrans-physics/tests/grmhd_window.rs) · [Fixture generator](../reference/upstream/grmhd_window.py)

Run `python reference/upstream/grmhd_window.py` with NumPy and Cargo installed to repeat the Rust comparisons. The script also accepts individual case names such as `mb09` or `iharm_mmks_heated`. The Python CI job runs all eight. To regenerate, use the built upstream c76cb11 checkout with the documented HARM3D, IHARM, MB09 and THICKDISK series patches plus the [bounds-checking corrections](../reference/upstream/grmhd-window-bounds.patch). HARM3D's native radial axis slice had only 11 entries for a 12-radius grid. Its periodic azimuth lookup accessed index zero before wrapping, and diagnostic coordinate reads used time-dependent field indices on a single spatial grid. An MB09 diagnostic queried an unallocated array before reading the grid. The patch corrects the HARM3D axis bounds and removes the invalid diagnostic reads.

Set `repo`, `upstream` and `build` to absolute paths. Compile each corrected model module and link its object before the native archive. Run the following from a shell with GNU Fortran and CFITSIO installed.

```sh
for model in harm3d iharm mb09 thickdisk
do
  mkdir -p "$build/$model"
  (
    cd "$build/$model" || exit 1
    gfortran -O2 -fcheck=all -fopenmp -I"$upstream" -c "$upstream/fluid_model_$model.f90" &&
    gfortran -fcheck=all -fopenmp -I"$upstream" -D"$(echo "$model" | tr '[:lower:]' '[:upper:]')_CASE" \
      "$repo/reference/upstream/grmhd_window.F90" "fluid_model_$model.o" "$upstream/libgrtrans.a" -lcfitsio -o native
  ) || exit 1
done
python "$repo/reference/upstream/grmhd_window.py" --native-dir "$build"
```

For standalone IHARM geometry storage, `GridWorkspace::new(determinants, tensors)` accepts the two independent native extents. The covariant and contravariant metrics each store ten components per cell. The coordinate Jacobian stores sixteen. Four allocation and release cycles, including zero and unequal extents, reproduce the native shapes and assigned-value sums. Rust initializes the buffers to zero. The original only allocates them. The exported IHARM camera header sets SDUMP to zero. These scratch buffers are available separately from that camera path. Link the [storage driver](../reference/upstream/iharm_grid_storage.f90) against the original archive to regenerate its fixture. The THICKDISK `coord_def` entry point has an empty body upstream. Calling it at each of five radial breaks reproduced the existing coordinate reference. [IHARM regression](../crates/grtrans-physics/tests/iharm_grid.rs) · [THICKDISK coordinate driver](../reference/upstream/thickdisk_coordinates.f90)

### Axisymmetric KORAL fluid sampling

The two-dimensional reference follows eight positions through a two-dump window in both KORAL and KORALNTH. The 4×16 grid varies density, temperature, velocity, magnetic field and three electron-bin populations across dumps. Rays include the inner edge and both polar masks. The five stages start at dump 40, accumulate fractional observer times to reach 41, then jump to 43 and 46. Across 1,800 comparisons of fluid quantities, four-vectors, metric components and electron-bin densities, the largest absolute difference divided by `max(1, abs(reference))` was 1.70×10⁻⁷ on x86-64 Linux. The native direct sampler and public wrapper produced identical records. [Native driver](../reference/upstream/koral_window.f90) · [Stored reference](../reference/fixtures/fortran/koral_window.txt) · [Rust test](../crates/grtrans-physics/tests/koral_window.rs)

KORALNTH now reports its bin count and Lorentz-factor bounds immediately after `initialize_fluid_model`. The native fixture returned three bins spanning 2 to 4,096 before sampling. The regression also checks that a reused Rust buffer clears masked bins. The native driver checks grid and field dimensions and verifies their release.

For reproduction, use the pinned upstream build with the [KORAL series patch](../reference/upstream/koral-series.patch). In addition to the documented record-width and history corrections, the patch removes a diagnostic access to the first electron bin when a thermal run has no bins. The bounds-checked public wrapper needs an allocated array even with zero bins. The driver supplies it for that case. Compile the corrected `fluid_model_koral.f90` and upstream `fluid.f90` with `-fcheck=all`, then link both objects before the upstream archive. Run the driver once without arguments and once with `wrapper` in an empty directory, saving and comparing their `koral_window.txt` files.

### KORAL3D snapshot window

The standalone volume comparison follows 12 positions across five observer times using two resident dumps. In addition to the electron-bin densities, later dumps change the density, electron temperature, Bernoulli parameter, four-velocity and magnetic field. Fractional advances of 10.125 and 9.875 accumulate to one dump interval. The 40- and 60-unit advances test replacing the two resident dumps and jumping past the window. Across 2,100 sampled components the largest absolute difference divided by `max(1, abs(reference))` was 1.04×10⁻⁷ on Linux. The direct and public native samplers wrote identical records. The driver also checks dimensions and deallocation of the fluid, grid, clock and electron-bin arrays. [Native driver](../reference/upstream/koral_volume_electrons.f90) · [Rust regression](../crates/grtrans-physics/tests/koral_volume_electrons.rs) · [Reference values](../reference/fixtures/fortran/koral_volume_window.txt)

To reproduce, use the KORAL3D reader corrections from the preceding section plus the azimuth-index and snapshot-shift corrections from [the series patch](../reference/upstream/koral3d-series.patch). Compile the corrected volume module with bounds checking. Link its object before the upstream library when compiling the driver. Run it once with `window` and once with `wrapper` in an empty working directory. Both modes write `koral_volume_window.txt`. The wrapper run supplies the three-column electron-bin array explicitly for the standalone volume sampler. The regular camera selectors use thermal volumes.

### KORAL3D long-format snapshots

Supply the same eleven-field header and four-digit dump suffix used for short files. For one-cell-per-line input, the reader recognizes the 38-column layout on the first cell and checks subsequent row widths. It also accepts native polar-column records split across physical lines or containing several cells on one line. For irregular records the camera identifies the layout from the total field count and then reads one polar column at a time. In one-based column order the long layout stores the magnetic four-vector in 25–28, the additional thermodynamic field (`Be` upstream) in 32 and the electron temperature in 33. Density and velocity occupy the same columns as in the short layout.

A 4×4 camera run uses a 12×20×8 generated volume, three frames and a rolling two-snapshot window. The field strengths and both thermodynamic inputs differ from the short-format test case. Across 432 pixel values, the largest per-frame normalized error was 3.08×10⁻⁸ for density, 2.63×10⁻⁶ per Stokes component with stored electron temperatures, and 1.35×10⁻⁶ with the `gmin=4` temperature prescription. The pinned public camera passes `doingnth=.false.` for all four KORAL3D selectors. This comparison covers thermal KORAL3D. [Camera regression](../tests/python/test_koral.py) · [Fortran output](../reference/fixtures/fortran/koral3d_long.txt)

To regenerate, apply the [series corrections](../reference/upstream/koral3d-series.patch) and the [long-format selection](../reference/upstream/koral3d-long.patch) to the pinned source. The latter changes the hardcoded `shortfile` selector. Build the executable and run `python reference/upstream/koral3d_long.py --grtrans /path/to/grtrans`. [Regeneration script](../reference/upstream/koral3d_long.py)

Using `--packed` with the regeneration script repacks every dump across physical lines, with comma separators and D exponents. All 432 values from the native executable were identical to the one-cell-per-line fixture. The Rust camera regressions also use repacked records in 2D thermal and electron-bin runs and in both 3D thermal formats. [Packed-input generator and camera checks](../tests/python/test_koral.py)

### Three-dimensional KORAL

The four KORAL3D model names read the upstream active short-file format. Set `fhfile` to an eleven-value formatted header and `fdfile` to a dump prefix. For `findf=40` the filename is `<prefix>0040`. Each dump repeats the header. The extra dimension after the polar size is the number of uniformly spaced azimuthal cell centers around a full circle. The 23-column cells run by azimuth, then radius, then polar angle. Rust interpolates the plasma in three spatial coordinates and uses header times for the rolling snapshot window. The 3D file stores a second thermodynamic field in column 22 (upstream `Be`). With `gmin<0` Rust uses the stored electron temperature. With `gmin>=1` the upstream `charles_e` prescription uses both fields. The same camera also accepts the upstream 38-column long-file layout. Both formats are tested on generated data. Production dumps remain unverified.

The [Python regression](../tests/python/test_koral.py) generates 12×20×8 snapshots with azimuth-dependent density, temperature, and field. Its camera uses the axisymmetric test deck above with the 3D filenames. Nine comparisons cover the four model names, `RHO` and `POLSYNCHTH`, two temperature prescriptions, and a three-frame thermal camera with two dumps loaded at once. The largest normalized error by Stokes component was 3.26e-6 across the three frames, 1.87e-6 for the disk, 1.50e-7 for the top jet, and 3.98e-7 for the bottom jet. Density-emission errors were below 3.3e-8.

An additional single-frame comparison against the original executable, without the reference patch, gave density error 2.86e-8 and maximum thermal Stokes errors 2.35e-6 with stored temperatures and 9.08e-7 with the temperature prescription.

To reproduce the series and mask results use `patch -p1` to apply the [3D reference patch](../reference/upstream/koral3d-series.patch) to c76cb11 before building the executable. It defines the magnetization used by the jet cut, avoids an out-of-bounds azimuth lookup and an uninitialized diagnostic column, and moves each full snapshot with its time component of velocity. In the short file the metric determinant is unused. Rust computes magnetization before applying the source cut.

In masked thermal cells the physical source and opacity vanish. Evaluating the polarization basis or normalizing the DELO coefficients there can introduce NaNs. When a thick DELO interval has a vacuum endpoint, the ratios of linearly interpolated emission and opacity to absorption tend to their values at the material endpoint. Both solvers use that limit. An independent constant-source slab test checks both endpoint orders. Before using the DELO endpoint limit, the test camera had undefined polarized intensities in all 16 disk pixels, 12 top-jet pixels, and all 16 bottom-jet pixels.

### Standalone transfer in Python

Use `from radtrans_integrate import radtrans_integrate as rt`. Call `rt.init_radtrans_integrate_data`, then `rt.integrate` and read `rt.intensity[:, :int(rt.nptsout)]` before calling `rt.del_radtrans_integrate_data()`. The distance grid, emission, opacity, cumulative optical depth and output length follow the upstream argument order. For LSODA, pass explicit tolerances. The original f2py wrapper supplies zeros for omitted optional parameters. Intensity has shape `(equations, samples)` in Fortran storage order. The module also exposes the standalone RHS, Jacobian, opacity, formal propagation and DELO operators.

The reference runs nine-point rays in all four modes with one and four equations. It compares the intensity history, truncated optical-depth interval, interpolation index, counters, DELO source vectors and matrices, as well as a second integration after modifying module state. It includes both thin and thick intervals. Across 306 operator values and 1,114 session values the largest absolute difference on Linux was 1.12×10⁻¹⁶. On macOS arm64 the nine-point spherical solve differed by 3.6×10⁻⁸ absolute in Stokes U. The test allows 3×10⁻⁶ relative plus 10⁻⁸ absolute for the spherical histories and 5% in adaptive step and evaluation counts. The final internal RHS evaluation lands in bracket 7 or 8 on this grid. A separate test compares the interpolation index at a prescribed coordinate exactly. Other modes retain their original tolerances. Python exposes zero-initialized buffers where the original spherical solver leaves unused samples undefined. The spherical camera accuracy limits in the main solver table still apply.

To regenerate, build the original Makefile’s `radtrans_integrate` target at c76cb11 and put that extension first on `PYTHONPATH`. For case-preserving f2py builds using modern C headers, undefine the complex-number macro `I` immediately after `#include <math.h>` in the generated C wrapper before compiling it. This preserves the original Stokes argument name. Run the following from the Rust repository, then repeat both scripts without arguments against the installed Rust wheel.

```sh
python tests/python/test_transfer_operators.py --record reference/fixtures/fortran/python_transfer_operators.txt
python tests/python/test_transfer_session.py --record reference/fixtures/fortran/python_transfer_session.txt
```

### Python synchrotron coefficients

`from polsynchemis import polsynchemis` exposes the 18 routine names generated by the original f2py build. It includes thermal and power-law coefficients, binned electron spectra with supplied centers and widths, the Planck function, six table lookups, index selection, interpolation and table allocation. Power-law calculations use the module’s live tables, so edits made in Python affect subsequent evaluations. Returned coefficient arrays have shape `(samples, 11)` and Fortran storage order.

The reference exercises both allocation modes and changes the emission table before recomputing the coefficients. It compares only the two columns assigned upstream by `synchpl`. Rust initializes the other columns to zero. The no-absorption wrapper follows the original positional call, which passes its argument named `T` as the field strength. Across 402 defined values the largest relative error was 2.8×10⁻⁹. The regression tolerance is 2×10⁻⁸. To regenerate, build the original `polsynchemis` extension and invoke the test with `--record reference/fixtures/fortran/python_polsynchemis.txt`. [Original-extension comparison](../tests/python/test_polsynchemis.py)

### Standalone Python plasma modules

The original Makefile builds four extensions for the electron cutoff, Maxwellian decomposition and SARIAF profiles. The wheel accepts the same import paths and argument names.

| Import | Callable | Reference comparison |
| --- | --- | --- |
| `from calcgmin import calc_gmin` | `calc_gmin_subroutine(p, theta, etas)` | Eight cutoff and normalization values at p=3. Largest relative difference 2.7×10⁻¹⁶. The documented p=3.5 undefined-coefficient convention also applies here. |
| `from calc_maxjutt import calc_maxjutt` | `calc_maxjutt_subroutine(...)` | All eleven emission, absorption and rotation coefficients at four plasma samples. |
| `from calc_maxcomp import calc_maxcomp` | `calc_maxcomp_subroutine(...)` | Five selections include an out-of-range component. The largest relative difference across both Maxwellian modules was 2.5×10⁻⁹. |
| `from sariaf import fluid_model_sariaf` | `init_sariaf`, `sariaf_vals`, `del_sariaf`, plus writable `riaf_*` module variables | Both density prescriptions, seven output fields, single-precision arrays and optional-argument behavior. Largest relative difference 1.3×10⁻⁷. |

These tests include scalar and strided inputs, Fortran array order and mutation of module state. The generated SARIAF extension passes zero for omitted optional arguments. To regenerate the 328 values, build the four original extension targets at c76cb11, put their directory on `PYTHONPATH` and run `python tests/python/test_electron_modules.py --record reference/fixtures/fortran/python_electrons.txt`. Run the same script against the installed Rust wheel without arguments for the comparison. [Test and reference generator](../tests/python/test_electron_modules.py)

### Standalone FITS image I/O

Enable `cfitsio` on `grtrans-io` to use `fits::FitsFile`. This interface uses the same C library as the upstream Fortran modules. It supports creating, reopening, closing and deleting a file, selecting and creating HDUs, reading and writing image headers, and writing integer, floating-point and text keywords. The typed pixel methods accept one-dimensional slices for arrays or multidimensional images in FITS storage order. Groups and starting pixels use one-based numbering. Floating-point null replacements use the corresponding real type. The original declares its null replacement argument as an integer even in the floating-point wrappers.

The reference program writes a 3×2 integer primary image, one single-precision image and one double-precision image. It updates pixel ranges and reads back the primary header and integer nulls. Both versions of the original FITS module produced the same 17,280 bytes with CFITSIO 4.6.2. The Rust test reads the original file, checks BLANK and NaN handling, and compares its own image data and user-supplied keyword cards byte for byte. The historical module accepts 40-character filenames and the active module accepts 100. Rust passes the supplied path to CFITSIO. The camera's default writer requires only Rust.

A second native driver reopens the same file and reads each HDU twice, into a flat array and into a 3×2 image. Both upstream modules reported identical results. Rust matched all 36 pixel values, six null flags, two complete keyword cards, and successful file deletion. The active module's extra integer, double and text keyword wrappers are covered across the two drivers. For the native floating-point reads, the driver supplies the bit representation of the intended null replacement in integer storage. The double occupies two adjacent 32-bit words on the tested GNU Fortran build. This records the original wrapper's calling convention on this platform. Rust accepts a typed floating-point replacement. [Native readback driver](../reference/upstream/fits_readback.f90) · [Readback, keyword and deletion outputs](../reference/fixtures/fortran/fits_readback.txt)

Install the CFITSIO development package and run `cargo test --locked -p grtrans-io --features cfitsio`. To reproduce the file, compile the reference with `gfortran -cpp fits.f90 fits_images.f90 -lcfitsio` and run in a directory without `images.fits`. For the historical module use `-DHISTORICAL` and `fits_prealwin_07102014.f90` in place of `fits.f90`. Then compile `fits_readback.f90` against the same module with the same flags and run it beside `images.fits`. [Reference driver](../reference/upstream/fits_images.f90) · [Original FITS file](../reference/fixtures/fortran/fits_images.fits) · [Rust comparison](../crates/grtrans-io/tests/fits_images.rs)

### Fortran input decks

The primary CLI reads both names in `&files` and all 84 declared fields in the six groups in c76cb11's `read_inputs.f90`. The groups contain 16 camera, 8 fluid, 15 emission, 4 general, 12 simulation-file and 29 analytic-model fields. Model-specific validation is recorded in each model's row. Some arguments in the original have no active consumer.

The reader accepts assignments on one line, comma or whitespace delimiters, quoted filenames with doubled quote characters, D exponents, null elements and repeat counts. The three numeric arrays (`nn`, `gridvals`, `coefindx`) accept one-based indices and strided sections. Partial assignments retain the other values. Character fields accept one-based substring assignments with either bound omitted. Short values are blank-padded and long values are truncated to the selected width. The reference decks exercise that behavior in filenames, model names and simulation identifiers. The eight main strings have 250-byte widths and the two launcher filenames have 200-byte widths. Standalone model widths follow their own declarations. Standalone model files have a separate comparison below.

For namelist cameras, `nweights=1` selects a unit weight. With two through six weights the camera uses that many entries from the original six-element table, rounded to Fortran default real precision. Explicit Python weight arrays retain their supplied double precision. MAXJUTT requires at least one weight and MAXCOMP at least two. The grid reader comparison includes empty, singleton and multiple frequency, accretion-rate and inclination grids, followed by release and reinitialization of the original module in the same process.

Six 4×4 POWERLAW cameras compare MAXJUTT and MAXCOMP with two, four and six weights at 345 GHz. All 384 single-precision Stokes values matched the pinned executable exactly on Linux. The regression limit for each nonzero Stokes image is a relative L1 error of 2×10⁻⁵.

To regenerate both comparisons from the upstream build produced by `scripts/build_upstream.sh`, set `upstream` to its built source directory and run from the Rust repository root.

```bash
repo=$PWD
work=$(mktemp -d)
(cd "$work" && gfortran -fcheck=all "$upstream/read_inputs.f90" "$repo/reference/upstream/namelist_grids.f90" -o grids && ./grids > grids.txt)
cmp "$work/grids.txt" reference/fixtures/fortran/namelist_grids.txt
python3 reference/upstream/maxwellian_cameras.py "$upstream/grtrans" "$work/maxwellian_cameras.txt"
cargo test --release -p grtrans --test namelist
```

The [reference deck](../reference/upstream/namelist_inputs.in) and the [Fortran readback](../reference/fixtures/fortran/namelist_canonical.txt) produce the same Rust input structure. The 3×4 THINDISK camera produced two images. The largest normalized per-Stokes difference from the upstream FITS data was 1.63×10⁻⁷. Stokes V was zero in both. To regenerate the readback, link the [driver](../reference/upstream/namelist_roundtrip.f90) with the original `read_inputs.o`, copy the reference deck to `inputs.in` and run the driver in that directory. The fixture strips trailing spaces from output records. To regenerate the camera, put upstream's `ch24_vals.txt` beside the deck and copy the [launcher deck](../reference/upstream/namelist_files.in) to `files.in` and run its `grtrans`. The fixture stores each frequency's FITS extension as 12 rows of four Stokes values.

### Standalone fluid model inputs

Rust callers can use `grtrans::inputs::read_model_inputs` to read the arguments or `load_model_from_file` to initialize the fluid. Both accept an optional filename and an initial `FluidArgs`. Fields omitted from a group retain their initial values. The Fortran modules leave several variables undefined until set, including the thin disk’s radius bounds. Supply those bounds in `FluidArgs` to reproduce a particular configuration. The main camera deck supplies its own arguments.

| Model | Default file | Group |
| --- | --- | --- |
| THINDISK, FFJET, NUMDISK, MB09, THICKDISK | Lowercase model name followed by `.in` | Lowercase model name |
| HOTSPOT, SCHNITTMAN | `hotspot.in` | `hotspot` (only HOTSPOT declares `bl06`) |
| HARM, HARM3D, HARMPI, IHARM | `harm.in` | `harm` (the three volume readers also accept `gfile`) |
| KORAL, KORALNTH, KORAL3D and its spatial selections | `koral.in` | `harm` |
| PHATDISK | `thindisk.in` and `phatdisk.in` | `thindisk` and `phatdisk`; a single explicit file must contain both |

Paths in the namelists are relative to the process working directory. The [reference program and input files](../reference/upstream/model_inputs/) run all 14 original module readers. To regenerate, compile `readback.f90` against c76cb11’s module directory and its `fluid_model_*.o`, `kerr.o`, `class_four_vector.o`, `phys_constants.o`, `math.o`, `interpolate.o`, and `interpolate_aux.o` with OpenMP enabled. Run beside `models.in` and `extended.in`. The program writes `canonical.txt` and `disk_samples.txt`.

Across the recorded inputs every declared field matched, including single-precision rounding and quoted paths. For PHATDISK at spin 0.5 with explicit radius bounds −1 and 10⁸, the largest relative differences on x86-64 Linux were 1.98×10⁻⁶ in flux and 1.50×10⁻⁷ in angular velocity. The three recorded zero fluxes matched exactly. The portable regression allows 2×10⁻⁵ and 2×10⁻⁶ relative error, respectively.

### Python camera entry points

The wheel supports the upstream import `from pgrtrans import pgrtrans`. Call `pgrtrans.grtrans_main(...)` with the original positional sequence or named arguments. It populates `ab[coordinate,pixel]`, `ivals[channel,pixel,camera]`, and `freqs[frequency]` as float64 arrays. Positions are taken from the first camera. Copy arrays you want to retain and call `del_pgrtrans_data()` before starting another run. A nonempty `outfile` uses the same FITS or binary writer as the CLI.

The direct `grtrans_python.run_image(**kwargs)` interface returns positions as `[pixel,coordinate]`, values as `[pixel,channel,camera]` and one frequency per camera. Both interfaces pass the seven coefficient flags and the supplied `epotherargs` to the Rust solver. For MAXCOMP these arguments are the temperature spacing, component selector and weights. The fluid-model table identifies the input formats used for each reader.

The [reference driver](../reference/fortran/test_pgrtrans_api.f90) calls the original Fortran module and writes its arrays directly. The 3×3 SARIAF case uses MAXCOMP, two inclinations, two frequencies and weights 0.23 and 0.77. The largest normalized per-camera Stokes errors were 6.98e-8 (I), 2.94e-7 (Q), 3.21e-7 (U) and 3.60e-8 (V). The original `grtrans_batch.grtrans.run_pgrtrans` also ran unchanged against the installed wheel and copied and released these arrays. CI tests the import, both calling conventions, cleanup, camera axes, and both file formats.

### IHARM flat exports

The format consumed by c76cb11 has a formatted header and little-endian float32 binary cells. For `findf=40` the first snapshot is `<fdfile>040.bin`. The three coordinates, density, internal energy, four fluid-velocity components and four magnetic-field components occupy 13 columns. Electron-heating dumps add the entropy as column 14. Indices vary fastest in azimuth. Both the modified Kerr-Schild (MKS) and radially varying MMKS polar maps are implemented. The upstream transfer path samples the upper cell in each dimension and wraps the azimuth. With `gmin>=1` the electron temperature follows the gas and magnetic pressure prescription. With `gmin=-1` the entropy column is required.

The [grid generator and camera regression](../tests/python/test_iharm.py) use 12×16×32 spatial cells, a 4×4 camera, and 230 GHz. Against the original executable the normalized density-emission errors were below 2.0e-8. The largest per-Stokes errors for thermal synchrotron were 8.5e-8 on MKS and 7.3e-7 on MMKS. A separate three-frame MMKS test with moving plasma and entropy-derived temperatures gave a maximum Stokes error of 9.6e-7 against the patched reference.

Each binary dump omits its timestamp. Upstream reads a single header for all dumps and otherwise derives a zero time interval. Rust uses the original nominal cadence of 20 simulation time units and a bounded snapshot window. The [series reference patch](../reference/upstream/iharm-series.patch) applies the same cadence, corrects the rolling copy length and velocity history, removes unused out-of-range coordinate reads, and bounds radial cell access. For regeneration, apply it with `patch -p1` before building Fortran. Start from `reference/fixtures/harm/inputs.in` and use the grid, camera, emission, and source settings from the Python regression. A different physical dump cadence and production simulation data remain unverified.

For standalone grid work, `iharm::Header::read` reads the original 17 parameters and the two unit scales present in radiation exports. Wrapped records, commas, repetition and Fortran exponents are accepted. `Header::uniform_grid` takes the two angular starts and three spacings explicitly. It returns simulation coordinates, radius, polar angle and azimuth at every point, with azimuth varying fastest. The upstream regular-grid helper uses one-based coordinate increments and interprets its third coordinate in turns. The active camera instead reads its three coordinate columns from the flat snapshot.

The upstream grid helper computes its array offset as `i*ny*nz + j*nz + k` with indices starting at one. At its nominal allocation size this runs past the array. The [reference driver](../reference/upstream/iharm_grid.f90) allocates a padding prefix and compares only the cells written by the unmodified routine. Rust returns those cells contiguously. Both the MKS and MMKS cases use a 3×2×4 grid. All 36 header fields (including both radiation scales) matched exactly, and the maximum difference across 288 coordinate values was 7.77×10⁻⁸ after scaling by `max(1, |reference|)`. To regenerate, compile the native driver against the built IHARM, interpolation, four-vector, Kerr, constants and math objects with OpenMP and run it in a writable directory. [Rust regression](../crates/grtrans-physics/tests/iharm_grid.rs)

### IHARM coordinate transforms

The scalar overload of `findx2iharm` in c76cb11 declares a result named `diff` and leaves every executable statement commented out. GNU Fortran 14 with `-Wall -Wreturn-type` reports that the return value is never set. Neither a returned zero nor any other observed scalar can serve as a reference. The inventory records one undefined upstream result for this overload. The shifted array overload and the MKS/MMKS routines used by image generation have defined coordinate comparisons. [Original scalar and array overloads](https://github.com/jadexter/grtrans/blob/c76cb11fa1396516f38ba6f972c68fbb5b5ae984/fluid_model_iharm.f90#L72)

`iharm::Header::theta`, `polar_residual` and `grid_coordinates` use the header’s MKS or MMKS metric. The inverse takes radius, polar angle and azimuth. It returns log radius, the grid polar coordinate and the original azimuth. Standalone callers can transform four-vector components with `mks_vector_to_ks` or `mmks_vector_to_ks`. The camera uses the same inverse and the snapshot reader uses both vector routines. The separate legacy array helper, `findx2iharm_array`, uses a shifted polar coordinate and the slope from the first row. Rust exposes its per-element value as `shifted_polar_residual`. The upstream scalar `findx2iharm` never assigns its return value and has no numerical reference.

The native driver uses ten positions from the north pole to just below the south pole, three polar slopes and both metrics. For MMKS it also varies the polynomial power, transition scale and radial smoothing. Across 600 output values the largest differences, scaled by `max(1, |reference|)`, were 1.51×10⁻¹⁶ in the forward angle, 2.23×10⁻¹⁶ in the residuals, 5.97×10⁻⁸ in the inverse coordinates and 3.55×10⁻¹⁶ in the transformed vector. These are Linux measurements. The MMKS vector transform differences polar angles in single precision. At exactly zero on either axis, the original increment vanishes. Rust uses a finite centered increment there, with a separate regression for three combinations of zero coordinates.

To regenerate `iharm_coordinates.txt`, link the native driver to the same IHARM and support objects as the standalone grid test above and run it in a writable directory. The GNU Fortran reference build moves the module namelist declaration below its variable declarations. [Native driver](../reference/upstream/iharm_coordinates.f90) · [Rust regression](../crates/grtrans-physics/tests/iharm_coordinates.rs)

### Standalone IHARM snapshot readback

`iharm::Header::read_snapshot` reads the flat export consumed by `read_iharm_data_file`. Supply the header, stream bytes and byte order. Each cell carries three grid coordinates, radius, polar angle, azimuth, density, internal energy, the two Boyer–Lindquist four-vectors and their covariant metric. Heated exports also supply electron entropy. The standalone reader accepts per-cell coordinates and consumes the prefix described by the header. The camera uses the same cell decoder and additionally checks its rectangular interpolation axes and exact dump length.

The native driver writes four 2×2×64 dumps with varying cell coordinates, velocities and fields, covering both metrics and both entropy layouts. GNU Fortran produced identical text readbacks for big- and little-endian streams. The Rust test samples twelve cells from each dump in each byte order, including the first and last cells. Across 3,504 values, density, internal energy and entropy matched exactly. On Linux the largest differences scaled by `max(1, |reference|)` were 1.65×10⁻⁷ for coordinates, 4.50×10⁻⁷ for the four-vectors and 4.07×10⁻⁷ for their metrics. The test also checks a trailing word and a stream truncated by one byte. Independent production exports remain unverified.

Build the native driver with the same objects as the IHARM grid reference. Run it once with `GFORTRAN_CONVERT_UNIT=little_endian` and once with `GFORTRAN_CONVERT_UNIT=big_endian` and compare the two copies of `iharm_snapshot.txt`. [Native driver](../reference/upstream/iharm_snapshot.f90) · [Rust regression](../crates/grtrans-physics/tests/iharm_snapshot.rs)

### MB09 snapshots and power profiles

Set `fname="MB09"`, `fgfile` to the grid filename, and `fdfile` to the dump prefix. At `findf=40` the reader opens `<fdfile>0040.bin`. Both files use four-byte Fortran sequential record markers. The grid stores three integer dimensions and three float64 coordinate arrays. Each dump has a field count followed by nine float32 fields, with radius varying fastest. Rust reads both byte orders. Rays use trilinear interpolation in polar angle, radius and periodic azimuth. Outside the radial grid Rust uses the inner-boundary vacuum convention, where upstream can read beyond the outer array.

Upstream sets the cadence to two simulation time units. The reference sequence starts at dump 40 with a two-dump window and advances twice by three units to test a fractional step and its carry. Compared with Fortran, the largest normalized per-frame, per-Stokes difference was 1.15×10⁻⁷ for a single snapshot and 1.11×10⁻⁷ for the sequence. Each error sums the absolute pixel differences and divides by the sum of the absolute reference pixels in that component. The sequence uses [a reference patch](../reference/upstream/mb09-series.patch) to fix the rolling slice length, shift the time component of the velocity with its snapshot, and wrap an azimuth subscript before reading it. The single-frame reference uses the original executable.

The wheel function `grtrans_python.mb09_jet_wind_power(grid, dump_prefix, index, spin)` returns two radial profiles in simulation units. The reference loads upstream's raw velocity columns for this diagnostic. The tests compare the two profiles at all 14 radii, including shells with both jet and wind cells, against the [Fortran driver](../reference/upstream/mb09_power.f90). The tests use generated grids. The total absolute profile error divided by the total absolute reference power was below 7.1×10⁻¹⁶ for each profile on Linux. Published MB09 data remain unverified.

To reproduce these fixtures, build two copies of c76cb11, applying `mb09-series.patch` to the second before building. Compile `reference/upstream/mb09_power.f90` against the first copy's GRTRANS library and module files. With NumPy and Astropy installed, run `python reference/upstream/regenerate_mb09.py ORIGINAL_GRTRANS PATCHED_GRTRANS POWER_DRIVER --out /tmp/mb09-reference`. The [wheel tests](../tests/python/test_mb09.py) also cover big-endian records and a truncated dump.

### MB09 coordinate transforms

`mb09::coordinates` provides the default defcoord=9 polar map in single and double precision and the alternative MKS6 polar map present in the same upstream module. Despite its name, the original `findx2mks6` evaluates the single-precision default map. The regular camera evaluates the double-precision default map when solving for its polar grid coordinate. MB09 and THICKDISK use the same radial stretching, inverse brackets and finite-difference increments. Their vector transforms and inverses select the polar map belonging to each model.

Twelve positions at five breakpoints exercise the scalar and array routines, including the default MB09 breakpoint of 25. Across 1,200 values, the largest differences scaled by `max(1, |reference|)` were 3.46×10⁻¹⁶ in radius or its residual, 1.51×10⁻¹⁶ in the double-precision polar results, 7.59×10⁻⁸ in the single-precision polar results and 1.88×10⁻¹² in transformed vectors. All 180 inverse coordinates matched exactly on Linux. With that inverse in the camera, the largest per-Stokes error was 1.15×10⁻⁷ for a single frame and 1.11×10⁻⁷ for the three-frame fixture in each byte order.

To regenerate, link the driver with the MB09, interpolation, four-vector, Kerr, constants and math objects with OpenMP. Run it in a writable directory to produce `mb09_coordinates.txt`. [Native driver](../reference/upstream/mb09_coordinates.f90) · [Rust regression](../crates/grtrans-physics/tests/mb09_coordinates.rs)

### HARMPI metric grids

Use `harmpi::read_grid(reader, dimensions, order)` to inspect a compact dump’s `gdump` geometry file. The writer emits a newline-terminated prefix and 58 float32 words per cell. Each returned point contains the three computational coordinates, physical r, theta and phi, ten coefficients of each symmetric metric, the metric determinant, and the sixteen coordinate derivatives in the original DRDX order. Metrics use upper-triangle row order. The standalone reader accepts either byte order and consumes precisely the requested cells. The camera continues to read little-endian HARMPI exports and retains the components used to transform compact-dump velocities and fields.

The reference writes distinct values in every grid column, including the two matrix triangles, then calls `read_harmpi_grid_file`. All 516 returned values matched on a 2×2×3 grid in each byte order. Link the [native driver](../reference/upstream/harmpi_grid.f90) against the pinned HARMPI, Kerr and four-vector dependencies. Run it in separate directories under `GFORTRAN_CONVERT_UNIT=little_endian` and `GFORTRAN_CONVERT_UNIT=big_endian`. Both runs produce the same numeric fixture. [Rust regression](../crates/grtrans-physics/tests/harmpi_grid.rs)

### HARMPI simulation headers

`harmpi::DumpHeader::read` exposes simulation time, three tile and global dimensions, ghost zones, coordinate origins and spacings, spin, gas index, radial bounds, mapping parameters, entropy and heating flags, and the number of columns per cell. The `fields` vector retains the optional tail in file order. The 46-word public header uses a different column layout from the extended header. The original tests for another word after the start of each optional group. For example, length 68 leaves the small-dump selector at its default. The Rust reader exposes an unassigned coordinate selector as `None`.

Across eleven headers of 37–70 words, the comparison checks 319 scalar readbacks from the pinned reader, including row widths for full, heated and small dumps. Every defined value matched on Linux. The comparison repeats the inputs as wrapped comma-separated records with Fortran exponents and as text followed by binary data. The wheel tests also compare images obtained with a separate header and the header in a simulation dump. Link the reference driver to the pinned HARMPI module and its dependencies to regenerate the fixture. The driver initializes two globals to distinguish an unassigned coordinate selector and start the public case with the full-dump setting. [Fortran driver](../reference/upstream/harmpi_header.f90) · [Rust regression](../crates/grtrans-physics/tests/harmpi_header.rs)

### Standard HARMPI coordinates

For standard MKS dumps, `harmpi::coordinates::grid_coordinates` maps radius, polar angle and azimuth into the simulation grid. The polar grid coordinate runs from −1 to +1. The inverse rounds the header slope to single precision before solving, as the original does. At the rounded single-precision south pole Rust returns +1. `polar_residual` evaluates the original equation in double precision. To reproduce the array overload, pass the slope from its first row for each point. `grid_vector_to_ks` takes the radial multiplier passed to the original routine, the grid polar coordinate and the double-precision header slope. The camera reader uses the dump's first coordinate as the radial multiplier.

The native driver uses ten positions at five slopes, evaluates the scalar and array residuals with different per-row slopes and checks that the vector's assigned metric survives the transform. On x86-64 Linux the largest absolute difference among 100 residuals was 1.12×10⁻¹⁶. All 150 inverse coordinates, 200 transformed vector components and 500 metric entries matched. The regression allows absolute differences of `1e-15` for the residual and `2e-6` for coordinates and components. Link the native driver against the original HARMPI, interpolation, four-vector, Kerr, constants and math objects with OpenMP and run it in a writable directory. [Native driver](../reference/upstream/harmpi_coordinates.f90) · [Fixture](../reference/fixtures/fortran/harmpi_coordinates.txt) · [Rust comparison](../crates/grtrans-physics/tests/harmpi_coordinates.rs)

### HARMPI BL3 coordinates

Use `Bl3Coordinates::default()` for the standalone upstream geometry or `DumpHeader::bl3_coordinates()` to construct the disk/jet map from an extended HARMPI header. A short BL3 header lacks the geometry needed to reconstruct that simulation. The map exposes radius, polar angle before and after cylindrification, inverse residuals and the grid-coordinate inverse. The inverse uses the original radial bracket [0, 10], polar bracket [−1, 1] and tolerance `1e-6`. The camera also supports rays outside the native radial bracket through its extended inverse. For `grid_vector_to_ks`, pass a compact dump's grid point to use its stored derivatives, or omit it to differentiate the cylindrified full-dump map. The output contains all four contravariant components.

The reference covers the original built-in geometry and an extended simulation header, with twelve positions per geometry including both hemispheres, the disk–jet transition and the stretched radial region. On x86-64 Linux, all 72 inverse coordinates and all 96 vector components with supplied derivatives matched the unmodified Fortran. Across 96 scalar and array radial results the largest difference scaled by `max(1, |reference|)` was 6.98×10⁻¹⁵. Across 72 angular values and residuals it was 8.94×10⁻¹⁴. For the 96 numerical vector components the largest scaled difference was 4.10×10⁻¹⁰. This last comparison uses the existing HARMPI reference correction to initialize the radius before differentiation. At x1 or x2 equal to zero Rust uses a finite centered increment.

Link the driver against the original HARMPI module and run with `grid` for the full coordinate and compact-vector fixture. Rebuild with the HARMPI series patch and run with `numeric` for full-dump vectors. The numeric-vector fixture contains the last four fields of each data row in that run, excluding header rows. [Native driver](../reference/upstream/harmpi_bl3_coordinates.f90) · [Reference correction](../reference/upstream/harmpi-series.patch) · [Grid fixture](../reference/fixtures/fortran/harmpi_bl3_grid_coordinates.txt) · [Numerical vectors](../reference/fixtures/fortran/harmpi_bl3_numeric_vectors.txt) · [Rust regression](../crates/grtrans-physics/tests/harmpi_bl3_coordinates.rs)

The built-in geometry has a separate comparison at 21 positions. The native driver evaluates the smoothing functions at and around their piecewise boundaries, folds coordinates over several angular periods, and tests the inner cylindrical map on both sides of its reference radius. All 462 scalar outputs matched a bounds-checked GNU Fortran 14 build on x86-64 Linux. On the optimized native build, the maximum scaled difference from that build was 1.35×10⁻⁸ for the final angle near the equator, where the inverse sine is sensitive to rounding. All other columns agreed to 2.5×10⁻¹⁶. The regression allows 3×10⁻⁸ for the final angle and 2×10⁻¹² for the other quantities. To regenerate the fixture, compile the native HARMPI module and driver with `-O0 -fcheck=bounds` and capture the driver's standard output. [Fortran driver](../reference/upstream/harmpi_bl3_kernels.f90) · [Fixture](../reference/fixtures/fortran/harmpi_bl3_kernels.txt) · [Rust comparison](../crates/grtrans-physics/src/models/harmpi/bl3.rs)

### Snapshot timing at dump boundaries

HARMPI, IHARM, MB09 and THICKDISK accumulate fractional observer time in double precision. The native code uses single precision for this offset in HARM, HARM3D and KORAL. At a frame interval of `spacing × (1 − 2⁻²⁶)`, the first two camera frames see the same dump. The third sees the next dump. Rounding the fractional offset to single precision previously advanced these four models a frame early. On the second frame of these density cameras, that produced normalized pixel errors of 11.5% for HARMPI, 10.9% for IHARM, 11.5% for MB09 and 77.2% for THICKDISK.

Each camera compares three 4×4 density frames from generated snapshots against a native GRTRANS executable. The maximum per-frame pixel error, measured as the sum of absolute differences divided by the sum of absolute reference intensities, was 4.79×10⁻⁸ for HARMPI, 1.22×10⁻⁸ for IHARM, 2.11×10⁻⁸ for MB09 and 1.06×10⁻⁷ for THICKDISK on x86-64 Linux. The test threshold is 5×10⁻⁶. To reproduce, run `snapshot_cadence.py HARMPI IHARM MB09 THICKDISK` with paths to the four executables built with the existing series corrections for each model. [Camera driver](../reference/upstream/snapshot_cadence.py) · [Model inputs and Rust binding regression](../tests/python/test_snapshot_cadence.py)

The standalone HARMPI test also samples a six-point ray on two successive time slices in 3×3×40 compact MKS dumps, once with electron entropy enabled and once without it. It checks initialization, a carry accumulated over three substeps, a one-dump shift, a jump longer than the two-dump window, and replacement of the entire window. All 2,208 returned field, four-vector and metric values matched on x86-64 Linux. Cold dumps have empty entropy arrays in Rust. A missing file during a two-dump replacement can be restored and the same step retried. The generated inputs exercise reader behavior and keep the four-vector comparisons independent of emission and transfer.

To regenerate `harmpi_window.txt`, compile the HARMPI module with the existing series correction and the native driver using `-O0 -fcheck=bounds`. Run the driver in an empty directory and copy its `window.txt` output. The native shift needs the documented array-bound and velocity-history corrections. The comparison excludes uninitialized native diagnostic timestamps. Independent production snapshots remain an open validation case. [Native driver](../reference/upstream/harmpi_window.f90) · [Reference corrections](../reference/upstream/harmpi-series.patch) · [Rust regression](../crates/grtrans-physics/tests/harmpi_window.rs)

### Standalone HARMPI snapshot reader

Use `harmpi::read_snapshot(reader, &header, grid, order)` with a parsed `DumpHeader`. A full dump contains its own coordinates and vectors. For a compact dump, pass the array from `harmpi::read_grid` to reconstruct its primitive velocity and magnetic field. The result keeps the six grid/physical coordinates, density, internal energy, both contravariant Boyer–Lindquist four-vectors with their local metric and, when present, all four entropy fields. The reader stops after the declared number of cells. A truncated cell or a missing or mismatched compact grid returns an error. The camera uses the same data decoder and additionally converts internal energy to pressure for transfer.

The native driver writes twelve 4×2×40 dumps covering full and compact layouts, MKS and BL3 coordinates, both settings of DOKTOT, and electron heating, conduction or neither. It reads each dump and records eight cells spanning the stream. Both byte orders gave identical native reference rows. Rust matched all 5,504 compared values within the specified tolerances. On x86-64 Linux, all coordinates, density, energy, entropy and vector components were exact. The largest scaled metric difference was 1.87×10⁻⁷. The test allows 5×10⁻⁷ for the metric and 2×10⁻⁷ for vectors, scaling each difference by `max(1, |reference|)`.

The full fixture uses the existing HARMPI patch to set the energy floor to zero and initialize the differentiation radius in full BL3 dumps. The original leaves the floor uninitialized. A separate original-executable comparison reproduced all 1,992 checked values outside the energy column for standard MKS and compact BL3. To regenerate, link the native driver with the corrected HARMPI module. Loop over its three integer arguments in order, compact flag (0, 1), BL3 flag (0, 1), and electron mode (0, 1, 2). Append each run’s `snapshot.txt` to the fixture after trimming trailing whitespace. With GNU Fortran set `GFORTRAN_CONVERT_UNIT=big_endian` to write and read the other byte order. Independent production-file readback remains open. [Native driver](../reference/upstream/harmpi_snapshot.f90) · [Reference correction](../reference/upstream/harmpi-series.patch) · [Fixture](../reference/fixtures/fortran/harmpi_snapshot.txt) · [Rust regression](../crates/grtrans-physics/tests/harmpi_snapshot.rs)

### HARMPI full and small dumps

Supply the simulation header in `fhfile` and the dump prefix in `fdfile`. For `findf=40` the reader opens `<fdfile>040`. Each binary begins with an ASCII header line followed by little-endian float32 cells, with azimuth varying fastest. Full dumps contain grid coordinates and four-vectors. Small dumps (`SDUMP=1`) use a separate 58-column geometry file in `fgfile` to reconstruct the flow four-velocity and magnetic field from primitives. The reader supports the 46-word legacy MKS header and extended headers. BL3 requires the extended header's disk and jet parameters. The shorter BL3 header omits them.

Both MKS and BL3 use the upper grid corner for transfer, matching c76cb11. MKS uses the upstream radial velocity multiplier. For BL3, the inverse camera map uses the original disk/jet polar mapping. Full dumps use derivatives of the cylindrified map for vectors, while small dumps take the Jacobian from the geometry file. The radial map and Jacobian are compared at 192 grid points. The upstream HARMPI driver fixes the dump spacing at one simulation time unit.

For thermal emission, `gmin >= 1` selects the gas and magnetic pressure temperature prescription. Values from zero up to one select Werner heating scaled by `muval`. For electron-heated dumps `-1`, `-2`, `-3`, and `-4` select entropy fields A through D. Following upstream, any other negative value selects field D. Asking for an entropy temperature requires the corresponding data.

Twelve 4×4 camera cases exercise both layouts, both coordinate maps, all four entropy fields and two three-frame sequences. The largest normalized error in a Stokes component was 2.07×10⁻⁶. The largest three-frame error was 1.52×10⁻⁶. Single-frame density and entropy cases with defined vector transforms use the original executable. The remaining cases use a [reference patch](../reference/upstream/harmpi-series.patch) that initializes the pressure floor and BL3 differentiation radius, bounds the radial lookup and corrects the rolling velocity, entropy and field copies. Without the pressure fix the original full-dump thermal image depends on uninitialized memory. Published HARMPI dumps remain unverified.

The [camera generator](../reference/upstream/regenerate_harmpi.py) selects the appropriate executable per case. Build c76cb11 both with and without the reference patch, then run `python reference/upstream/regenerate_harmpi.py ORIGINAL_GRTRANS PATCHED_GRTRANS --out /tmp/harmpi-reference` with NumPy and Astropy. The [original grid driver](../reference/fortran/test_harmpi_bl3_grid.f90) regenerates the BL3 coordinate and Jacobian table used to construct the synthetic data.

### Standalone THICKDISK grid dumps

Use `thickdisk::read_grid_dump(&bytes, DumpFormat::Formatted)` or `DumpFormat::Binary(order)` for grid files with a 30-field header and at least 53 columns per cell. The native grid routine returns its timestamp and six double-precision coordinates per cell (x1, x2, x3, radius, polar angle and azimuth). Radius varies fastest in file order. The formatted reader performs one list-directed read per radial slab, including continuation lines, and skips any remaining fields at the end of the last record of that slab. The separate sequential MB09-style grid format has its own reader.

For binary files the standalone routine reproduces the original byte offset, derived from the last occurrence of the column count in the header's first record. Check `header.legacy_header_length` against the actual body offset when inspecting an unfamiliar dump. Eight extra spaces after a two-digit column count make the original start one double early. A separate comparison reproduces the resulting shift in all 576 coordinates. The camera uses the physical body boundary for its existing full-grid loading path.

Two column widths on 4×4×3 and 4×2×3 grids exercise both byte orders and formatted slabs split across lines with a trailing unused field. All 2,592 coordinates and twelve timestamps matched on Linux. Both binary shapes and the square formatted cases use the original build. The rectangular formatted case uses the existing shape correction because the original dimensioned its buffer using the polar extent and assigned it to a radial slab. To regenerate in an empty directory, run the native driver with `binary square` and then `binary rectangular`. Each invocation appends to `readback.txt`. Repeat in separate directories for the big-endian GNU Fortran run, the formatted comparison or `padded square`. [Native driver](../reference/upstream/thickdisk_grid_readback.f90) · [Formatted reference correction](../reference/upstream/thickdisk-formatted.patch) · [Fixture](../reference/fixtures/fortran/thickdisk_grid_readback.txt) · [Rust regression](../crates/grtrans-physics/tests/thickdisk_grid_readback.rs)

### Standalone THICKDISK field-line reader

Pass the field-line file bytes, `DumpFormat`, the grid's six coordinates per cell and the `jonfix` switch to `thickdisk::read_fieldline_dump`. The original recomputes the polar angle from the grid coordinates and uses the stored physical radius and azimuth when assigning metrics. Each cell exposes that angle, density, pressure and the contravariant velocity and magnetic four-vectors with their Boyer–Lindquist metric. The reader obtains the timestamp from the header. The pinned field-line subroutine leaves its separate output-time argument unassigned. The camera shares the same cell conversion.

Eight native cases vary the column count (11 or 15), the outer radius and its associated stretch breakpoint, and the magnetization floor. The original binary reader runs on 449,832 cells so its hard-coded diagnostic print indices are in bounds. The first 24 cells of each case supply the reference values. Rerunning on 4×3×2 cells with the existing small-grid diagnostic correction reproduced all 4,032 values exactly. The small-grid formatted case also uses the reference correction for list-directed reads. It matched the binary fixture, including when each radial slab continued onto a second line with an unused trailing field.

Rust checks 12,096 values across the two binary byte orders and the formatted records. Density and pressure were exact, including 132 cells set to the native `1e-18` floor. The largest differences scaled by `max(1, |reference|)` were 1.69×10⁻¹⁶ for polar angle, 8.10×10⁻⁹ for vector components and 1.49×10⁻¹⁵ for metric components. The tests allow 2×10⁻⁷ for vectors and 10⁻¹² for angles and metrics.

To regenerate, link the driver against the original THICKDISK module, run with `large` in an empty directory and use the resulting `readback.txt`. Link against the THICKDISK series and formatted corrections for the small-grid `binary` and `formatted` runs. Run each in a fresh directory and compare the outputs. GNU Fortran's `GFORTRAN_CONVERT_UNIT=big_endian` selects the other byte order. [Native driver](../reference/upstream/thickdisk_fieldline.f90) · [Small-grid correction](../reference/upstream/thickdisk-series.patch) · [Formatted correction](../reference/upstream/thickdisk-formatted.patch) · [Fixture](../reference/fixtures/fortran/thickdisk_fieldline.txt) · [Rust regression](../crates/grtrans-physics/tests/thickdisk_fieldline.rs)

### THICKDISK coordinate transforms

`thickdisk::coordinates` exposes the simulation radius, the MKS6 polar angle in both precisions, the active and legacy inverse residuals, the inverse coordinate transform and the grid-to-Kerr–Schild vector transform. The THICKDISK camera now uses the original inverse on its supported brackets. The Fortran routine rounds the radial breakpoint to single precision before inversion, evaluates the MKS6 polar residual in single precision and returns azimuth in turns. The standalone Rust inverse returns `None` for coordinates outside the original search brackets. At zero radial or polar grid coordinate, the original finite-difference vector transform divides by zero. Rust takes a finite centered step, as in the snapshot reader.

A native driver compares scalar and array overloads at twelve positions and five radial breakpoints, including both breakpoints used by the upstream snapshot reader. Across 960 comparisons the largest differences scaled by `max(1, |reference|)` were 3.46×10⁻¹⁶ in radius or its residual, 1.51×10⁻¹⁶ in the double-precision angle or legacy residual, 7.59×10⁻⁸ in the single-precision angle or its residual, 6.99×10⁻⁹ in inverse coordinates and 1.65×10⁻⁹ in transformed vector components. All five downstream camera comparisons also passed against their original fixtures. To regenerate, link the native driver with the THICKDISK, interpolation, four-vector, Kerr, constants and math objects with OpenMP and run it in a writable directory. [Native driver](../reference/upstream/thickdisk_coordinates.f90) · [Rust regression](../crates/grtrans-physics/tests/thickdisk_coordinates.rs)

### THICKDISK field-line dumps

Set `fname="THICKDISK"`, `fgfile` to the grid and `fdfile` to the dump prefix. Snapshot 40 is `<fdfile>0040.bin`. The field-line file has a 30-number ASCII header followed by little-endian float32 cells. The regular grid has a similar header followed by float64 cells. The original also accepts a sequential-record grid named `thickdisk7grid.bin`. Rust detects that layout by its first record and accepts either byte order for the grid. Radius varies fastest in both layouts. The calculation uses the modified polar map, the radius break selected by the outer radius and the original azimuth edge treatment. `fjonfix=1` applies the original magnetization-dependent density and pressure floor.

The standalone `grtrans_physics::models::thickdisk::Header::read` reads the 30-field list and leaves the stream at the next record. It exposes the grid dimensions, starts and spacings, coordinate convention, black-hole and gas parameters, time and column count. The original `header_len` output comes from a backward search for the column count in the first 500 characters. A wrapped header, a three-digit count or a count outside that window can give an offset different from the physical start of the payload. Rust exposes that result as `legacy_header_length` and consumes the complete record before reading grid or fluid cells. The reader accepts up to 65,536 bytes of header text and permits a singleton axis. The interpolated camera requires at least two cells per axis.

Five native cases cover both spin signs, repeated values, commas, D exponents, wrapped records, trailing fields and the 500-character search boundary. All 95 comparisons of grid and model metadata and the legacy offset matched Fortran exactly on Linux. The Rust test also checks stream alignment before a binary payload. In the Python camera, wrapping both grid and dump headers produced the same 192 Stokes samples across three frames as the ordinary binary files. To regenerate the fixture, link the driver with the pinned GRTRANS modules and run it in a writable directory. [Native header driver](../reference/upstream/thickdisk_header.f90) · [Header regression](../crates/grtrans-physics/tests/thickdisk_header.rs)

On a generated 14×16×8 grid, normalized per-Stokes errors in the single-frame thermal images were below 8.3×10⁻⁷, with and without the density-floor switch. A three-frame sequence with changing velocities and fractional observer steps agreed within 3.3×10⁻⁶. The polarized power-law test uses the formal integrator and agreed within 6.3×10⁻⁵. Its weakest agreement was in Stokes U. The same case with unpatched Fortran DELO produced non-finite values. Each error sums absolute pixel differences and divides by the reference component's absolute pixel sum.

The wheel function `grtrans_python.thickdisk_diagnostics(grid, dump_prefix, index, spin, jonfix=True, magnetic=False)` returns a dictionary of 28 radial profiles and 13 arrays indexed by radius and polar angle. Names follow the Fortran routines. Examples include `mdot` (accretion rate), `thetad` (disk thickness), `jet_power` and `wind_power`. Set `magnetic=True` for the magnetization selection or use the default enthalpy and outflow selection. All 41 quantities are tested using both selections. The maximum summed absolute difference normalized by the reference quantity was 3.2×10⁻⁹. A shell with no selected outflow has undefined mean outflow velocity and returns NaN.

The [reference patch](../reference/upstream/thickdisk-series.patch) removes unconditional debug reads at cells 2,223 and 449,827, bounds the radial index, takes the time from each dump header, and corrects rolling array lengths and velocity history. It makes the small-grid and time-series comparisons reproducible. The earlier HARM family of readers uses its own time conventions.

Build c76cb11 with the patch and link the [profile driver](../reference/upstream/thickdisk_profiles.f90) to that build. With NumPy and Astropy installed, `python reference/upstream/regenerate_thickdisk.py PATCHED_GRTRANS PROFILE_DRIVER --out /tmp/thickdisk-reference` writes the reference images and profiles. Rust also reads formatted grids and field-line dumps with whitespace or comma-separated numeric columns, Fortran D exponents and repeat counts. Keep the same 30-value header, cell order and filenames. The grid and snapshot encodings are detected independently. In single- and three-frame thermal comparisons the formatted and binary Fortran paths produced identical Stokes values at the nine-digit fixture precision. Rust's mixed-format and all-text runs reproduced its binary camera values exactly. Original research dumps remain unverified.

The upstream camera always selects binary input. To reproduce its formatted reader, apply the [formatted-input patch](../reference/upstream/thickdisk-formatted.patch) after the series patch in a second checkout. This selects the formatted routines, fixes the grid scratch array dimensions, and uses formatted reads on the field-line text stream. Pass the resulting executable as `--formatted-grtrans EXECUTABLE` to the same generation command.

### Standalone geokerr in Python

Install the wheel and import `from geokerr import class_geokerr`. The module provides the array allocation, pixel initialization, ray calculation and cleanup calls used by upstream’s `geokerr_interface.py`. For an existing copy of that driver, `geokerr().run_camera(...)` returns the original nine arrays. The low-level module exposes the radial case in `ncase` and per-sample turning counts in `tpmi` and `tpri`. Array views remain valid during each calculation.

The reference covers nine rays from 3×3 cameras with spin 0.9375, using rectangular GEOR, circular GEOMU with turning-point refinement and circular GEOMU with coordinate-time integration disabled. Turning counts and radial cases matched exactly. The largest absolute differences were 7.0×10⁻¹⁰ for time, 4.7×10⁻¹⁰ for affine parameter, and 2.0×10⁻¹⁴ for azimuth. Disabled integrals have no defined upstream value. Rust initializes those outputs to zero. The original Python wrapper can pass extra-point parameters while allocating only the unrefined length. Rust ignores these parameters when refinement is disabled. File-mode 0 has its input reads commented out at c76cb11.

To regenerate the fixture with GNU Fortran, run the following from a scratch directory. Set `UPSTREAM` to the pinned checkout and `PORT` to this repository. The driver seeds fields the original leaves unassigned and reserves space for its turning-point writes.

```sh
gfortran -O2 -fopenmp -std=legacy -ffixed-line-length-none -c "$UPSTREAM/geokerr_wrapper.f"
gfortran -O2 -fopenmp "$UPSTREAM/class_geokerr.f90" "$PORT/reference/upstream/geokerr_module.f90" geokerr_wrapper.o -o reference_driver
OMP_NUM_THREADS=1 ./reference_driver > geokerr_module.txt
PYTHONPATH="$UPSTREAM" python "$PORT/tests/python/test_geokerr_api.py"
```

### Interactive geokerr camera

With CLI `standard=99`, the dialogue reads spin, inclination cosine, grid, pixel counts, samples per ray and the optional saved-parameter filename. It resolves to a single-inclination standard-1 camera. The circular grid takes its inner radius from the first `gridvals` entry. The original output-file prompt has no active file writer. The GRTRANS CLI writes its usual camera output to `ofile`. An equivalent explicit deck produces the same Rust image bytes.

In Python, pass the returned settings to the original driver as `geokerr().run_camera(**prompt_camera())`, after `from geokerr import prompt_camera` and `from geokerr_interface import geokerr`. This lets the driver allocate buffers for the selected grid. For existing low-level calls, `class_geokerr.pixel(99, ...)` fills an already allocated, matching-size pixel grid.

For a direct reference, link the [prompt driver](../reference/upstream/geokerr_prompt.f90) with c76cb11's `geokerr_wrapper.o`. Run it with each dialogue from [the Python regression](../tests/python/test_geokerr_prompt.py). The two resulting `pixels.txt` arrays, in circular then rectangular order, form the fixture. All 12 camera quantities for each of the 18 pixels agreed within 2×10⁻¹² absolute plus 2×10⁻¹³ relative. Tests also check that spin and inclination retries consume the next input and that saved files preserve the original seven numeric records.


### Sparse integer work-array inputs

For an existing Fortran input, pass its IWORK slice to `SparseSource::from_iwork` (DLSODES) or `ImplicitSparseSource::from_iwork` (DLSODIS), then pass the returned source to the initializer or reconfiguration method. Use the slice length to specify LIW. Both readers accept the original one-based column pointers and row indices starting at IWORK(31). With supplied structure, DLSODIS reads two successive descriptions for MOSS=0 and only the mass description for MOSS=3 or 4. If a slice ends partway through a description, `SparseInputError::Short { required, .. }` gives the first length that Fortran reports in IWORK(18) for that prefix. A longer prefix can reveal another requirement.

The four-equation decay comparison runs 41 integer capacities from 20 through 60 words with eight DLSODES and ten DLSODIS method flags, both at initialization and after an accepted interval. All 1,476 statuses and integer lengths agreed. All 568 rejections preceded the first RHS or residual evaluation on that call. Across all returned and retained states, the maximum absolute component difference on x86-64 Linux was `7.994e-15` (test tolerance `5e-12`). In 83 successful DLSODES continuations with numerical correctors, Rust refreshed the factorization and made one or three extra RHS evaluations. All other callback counts matched. These cases use ample real workspace. To regenerate the fixture, compile the driver with the upstream `odepack_aux.o` and OpenMP and run it once. [Fortran driver](../reference/upstream/sparse_integer_input.f90) · [Fixture](../reference/fixtures/fortran/sparse_integer_input.txt) · [Rust comparison](../crates/grtrans-transfer/tests/sparse_integer_input.rs)


### MB09 and THICKDISK coordinate grids

Use `mb09::CoordinateGrid::read(&bytes)` or `thickdisk::CoordinateGrid::read(&bytes)` for the original `read_mb09_grid_file` entry point in either module. The result holds the three grid dimensions and three f64 arrays in Fortran cell order, with x1 varying fastest. The reader preserves singleton axes and coordinates that vary across multiple axes. Camera interpolation requires separable, increasing axes with at least two cells in each dimension.

The twelve generated native files cover both byte orders with four-byte record markers, ordinary and chained subrecords, and records with trailing values. A regular 3×2×2 grid exercises camera axis order. A nonseparable 1×2×3 grid exercises standalone readback, and a 0×2×3 grid exercises empty records. Both Fortran modules read every file. All 432 coordinate values and all dimension triples matched exactly. Separate camera checks re-encode the same generated simulation grid with padding and split records, then compare the MB09 intensity image in each byte order and the THICKDISK thermal Stokes image in little-endian order. These cases use generated simulation data. [Original driver](../reference/upstream/mckinney_grid.f90) · [Fixture](../reference/fixtures/fortran/mckinney_grid.txt) · [Standalone comparison](../crates/grtrans-physics/tests/mckinney_grid.rs) · [MB09 camera](../tests/python/test_mb09.py) · [THICKDISK camera](../tests/python/test_thickdisk.py)

To regenerate, link the driver against the two fluid-model objects and their dependencies from the [reference build](../reference/README.md). With GNU Fortran, build the driver once with default records (`plain`) and once with `-fmax-subrecord-length=7` (`split`). Run each executable with `GFORTRAN_CONVERT_UNIT=little_endian` and `big_endian`, and second arguments `0`, `1` and `2` in that order. Pass `<layout>_<byte_order>_<second_argument>` as the first argument. Concatenate the resulting text files in that same order.


### MB09 snapshot fields

`mb09::read_snapshot` takes the dump bytes, a Boyer–Lindquist radius and polar angle per cell, and the black hole spin. It returns the nine single-precision fields from the original `read_mb09_data` call and calculates the time component of the four-velocity with the same metric precision. The three stored velocities are dr/dt, dθ/dt and dφ/dt. The camera subsequently converts them to the local frame. A spacelike input velocity gives an undefined uᵗ while its other fields remain readable.

Eight generated six-cell dumps cover both byte orders, split and ordinary sequential records, and unused trailing values. All 432 stored fields and all 40 finite uᵗ values matched the Fortran readback exactly on x86-64 Linux. The eight spacelike entries returned NaN in both implementations. A camera test checks that re-encoding both the grid and the snapshot with split records preserves the standard density image in each byte order. To reproduce, use the [grid fixture build procedure](#mb09-and-thickdisk-coordinate-grids) with `mb09_snapshot_reader.f90`, the MB09 module, `-fmax-subrecord-length=3` for the split build, and layout arguments 0 and 1. [Fortran driver](../reference/upstream/mb09_snapshot_reader.f90) · [Fixture](../reference/fixtures/fortran/mb09_snapshot_reader.txt) · [Rust comparison](../crates/grtrans-physics/tests/mb09_snapshot.rs) · [Camera comparison](../tests/python/test_mb09.py)


### Standalone NUMDISK tables

`TemperatureTable::allocate(nr, nphi)` provides writable radius, azimuth and temperature columns. Dropping the table releases all three arrays. Five consecutive calls to the original allocation and release routines cover empty axes, a singleton radius, and rectangular tables. All 93 assigned single-precision values matched on Linux. Rust zero-initializes new cells, while the original initializes them when loading the data record. To reproduce, compile `reference/upstream/numdisk_storage.f90` against the original module files and `libgrtrans.a`, then run `cargo test --release -p grtrans-physics --test numdisk_table`.

`numdisk::TemperatureTable::read(bytes, temperature_scale, radius_scale)` returns the dimensions and all three arrays from `initialize_numdisk_model`, in radius-fastest order. The initializer applies the radius and temperature scales in single precision and keeps each azimuth as stored. The standalone reader also accepts singleton axes and empty tables. Camera sampling requires at least two cells per axis and increasing radial and azimuthal bounds.

The native comparison covers a rectangular 4×3 grid with coordinates varying across both dimensions, a 1×4 grid with a negative temperature scale, and a 3×0 grid. GNU Fortran wrote each in little- and big-endian order with ordinary or chained records. The singleton cases include unused fields at the end of each logical record. All 192 array values and all twelve dimension pairs matched. Re-encoding the eight-by-eight Python camera table with padded and split records gave the same Stokes image in each byte order. [Reference driver](../reference/upstream/numdisk_table.f90) · [Reference output](../reference/fixtures/fortran/numdisk_table.txt) · [Table comparison](../crates/grtrans-physics/tests/numdisk_table.rs) · [Camera comparison](../tests/python/test_python_api.py)

For the standalone `numdisk_vals` entry point, `Numdisk::sample` returns temperature and angular velocity for each input radius and azimuth. The camera wraps azimuth before sampling. Direct callers can pass the raw table azimuth, including values outside one full turn. On an 8×8 table at spins −0.5, 0 and 0.9375, all 72 temperatures and all 72 angular velocities matched exactly on x86-64 Linux (angular velocity test tolerance `2e-7`). The upstream sampler sizes temporary coordinate arrays using the square root of the cell count. The reference therefore tests square grids for sampling. Fortran leaves radial indexing outside the grid unchecked. Rust returns the unit-temperature floor there. To regenerate this fixture, build and run the sampling driver once with the same objects as the table reader. [Fortran samples](../reference/upstream/numdisk_samples.f90) · [Sample output](../reference/fixtures/fortran/numdisk_samples.txt)

To regenerate, link the driver against the NUMDISK and THINDISK modules and their dependencies from the [reference build](../reference/README.md). Build once normally (`plain`) and once with `-fmax-subrecord-length=3` (`split`). Run each build with `GFORTRAN_CONVERT_UNIT` set first to `little_endian` and then to `big_endian`, using layout numbers 0, 1 and 2. Pass `<build>_<order>_<layout>` and the layout number as the two arguments. Concatenate the emitted text files in that order.


### Sparse matrix preprocessing with limited storage

`SparsePattern::dprep_storage` and `dprepi_storage` reproduce the matrix work-array diagnostics in DLSODES and DLSODIS once the column structure is known. Pass the matrix capacity in double-precision words and the analytic or numerical chord corrector. DPREPI also needs the structure discovery mode (MOSS), which affects temporary storage. Use `SparsePattern::from_implicit_columns` for an implicit mass/Jacobian union that can have missing diagonal entries. `symmetric_upper_nonzeros()` gives CNTNZU’s strict upper-triangle count for the symmetrized structure.

The returned `flag` (IPPER) identifies success (0), insufficient space for structure (−1), column groups (−2), ordering (−3) or factorization (−5), or another factorization error (−6). `matrix_words` (LREQ) is the size reported at the stage reached. The original driver also reserves history and scratch vectors and applies its own minimum before reporting IWORK(17).

The native tests sweep every capacity from 0 through 600 on one-, seven- and twelve-equation matrices. The four structures cover diagonal, asymmetric, dense and structurally singular input, with supplied and inferred patterns and both correctors. All 115,392 flags and lengths matched, including 83,514 successful calls. The symmetrized edge counts also matched CNTNZU. To regenerate, build the native driver with the pinned `odepack_aux.o` and OpenMP, then run it once. [Native driver](../reference/upstream/sparse_preprocess.f90) · [Fixture](../reference/fixtures/fortran/sparse_preprocess.txt) · [Rust comparison](../crates/grtrans-transfer/tests/sparse_preprocess.rs)


### Full sparse driver real-workspace limits

For a Fortran caller’s LRW, wrap the source with `SparseAllocation::with_real_words(source, lrw)` in `dlsodes` or `dlsodis`. Use `.with_initial_order(max_order)` on the allocation to size an initial order cap. For ISTATE=3, pass an allocation to the existing reconfiguration or equation-reduction method and supply its new order caps through `StepLimits`. Each allocation describes that call. Ordinary advances reuse the accepted layout. A rejection returns `SolverError::SparseWorkspace { required, preprocess_flag }`. The required length is IWORK(17) at the stage reached and may change on retry. A zero flag means an overall size check failed. Negative flags come from the matrix preprocessor.

The four-equation reference varies LRW from 20 through 200 words and tests eight DLSODES and ten DLSODIS method flags. It covers default and limited initial orders, supplied and computed initial derivatives, accepted-history continuation, and reduction to two equations with an order cap. All 14,842 statuses and reported lengths matched. RHS or residual evaluation counts matched on all 6,112 rejections. Eighteen native continuations recovered after an early rejection and retry with more storage. Rust tests also retry the tightest rejected allocation for each of those continuations and check that accepted time, order, error estimate and step count survive rejection.

Across 29,940 accepted components, the largest state difference from the unmodified Fortran was `2.35604e-6`. The difference exceeded `5e-12` on 108 DLSODES continuations. The original can retain obsolete numeric factors after workspace relocation. Repeating all successful DLSODES continuations with the existing [numeric refresh patch](../reference/upstream/dlsodes-refresh.patch) gave exactly the Rust states on x86-64 Linux. The test allows `3e-6` for the four affected method flags on ordinary continuation and `5e-12` on the other cases and on the refreshed comparison.

Build the [reference driver](../reference/upstream/sparse_integer_input.f90) against the original `odepack_aux.o` with OpenMP and run with `--real`. To reproduce the refresh fixture, relink with the patched object, repeat the run and retain the successful DLSODES continuation records (columns 1, 2 and 6 equal 1, 2 and 2). The normal run without arguments still regenerates the integer input cases. [Original outputs](../reference/fixtures/fortran/sparse_real_workspace.txt) · [Refresh outputs](../reference/fixtures/fortran/sparse_real_refresh.txt) · [Rust comparison](../crates/grtrans-transfer/tests/support/sparse_real_workspace.rs)


### Combined sparse work-array limits

Call `SparseAllocation::dlsodes_work_arrays(iwork, lrw, moss, threshold)` or `SparseAllocation::dlsodis_work_arrays(iwork, lrw, moss)` through the corresponding solver, reconfiguration or reduction interface. The length of the integer slice is LIW. When both arrays are short, the driver first checks the real workspace minimum and reports the integer pointer-prefix bound. Once the real minimum fits, it reads just enough of each integer descriptor to establish the next bound. After complete descriptors are available, sparse matrix preprocessing can report a larger real requirement. `SolverError::SparseWorkArrays` identifies the first insufficient array, the current real and integer bounds (IWORK entries 17 and 18), and the matrix preprocessing flag. Initial order caps and retained history after equation reduction affect the real requirement.

The native comparison varies LIW from 20 to 55 and tries six real capacities for each method and phase, including one word below and exactly at the preliminary real minimum. It covers both initialization modes of DLSODIS, ordinary starts, continuations, reducing four equations to two, supplied and discovered matrix structures, and capped order. Rust matched all 17,712 statuses, both output lengths and all 13,050 rejection callback counts. The selected array agreed on all 7,986 real and 5,064 integer rejections. Across the 4,662 accepted calls, the largest state difference was 2.36×10⁻⁶ on the previously documented DLSODES matrix-factor refresh cases. A separate test retries both solvers on the same accepted history after a real-array rejection followed by an integer-array rejection.

To reproduce, run the existing driver with `--combined-quiet` against the original ODEPACK object and save its output. Upstream suppresses XERRWD’s message text. Rebuild with the one-line message-printing patch and run with `--combined` to identify the array named by the solver. The statuses, bounds, rejection callback counts and accepted states matched between these two native builds. [Native driver](../reference/upstream/sparse_integer_input.f90) · [Message-printing patch](../reference/upstream/sparse-workspace-messages.patch) · [Rust regression](../crates/grtrans-transfer/tests/support/sparse_real_workspace.rs)

### Residual failures during sparse discovery

With packed work arrays, DLSODIS returns `SolverError::SparseDiscoveryResidual` when the residual callback stops or rejects a trial during matrix discovery. The error identifies the base call or the zero-based perturbed column, the callback reason, and the real and integer bounds reported in IWORK(17:18). The native driver returns ISTATE = −3. The corresponding preprocessing flags are −7 for IRES = 2 and −8 for IRES = 3. Callers using a typed sparse source continue to receive the existing residual errors.

The four-equation fixture covers Adams and BDF, supplied and computed initial derivatives, reconfiguring an accepted solution and reducing it to two equations. It uses ample workspace. Rust matched both work lengths, the callback count, its input purpose and the rejection reason in all 176 cases. The 64 first-call cases use the unmodified Fortran. For later numerical columns, the original returns from DPREPI before assigning its error flag or required length. An isolated native check verifies this on all four columns for both callback reasons and both numerical discovery modes. The 112 full-driver column cases use a patch routing those two exits to DPREPI’s existing residual error handler. After a failed reconfiguration or reduction, the Rust test also advances the previously accepted system and checks its solution against exponential decay.

To reproduce, link the driver against the original OpenMP `odepack_aux.o`. Run with `inspect` for the isolated check and with `base` for the first 64 fixture rows. Apply the patch to a copy of the pinned source, rebuild the object, relink the same driver and append its `columns` output. Running `base` against the corrected build produces identical output. [Native driver](../reference/upstream/dlsodis_discovery.f90) · [Reference correction](../reference/upstream/dprepi-residual-return.patch) · [Fixture](../reference/fixtures/fortran/sparse_discovery_residual.txt) · [Rust regression](../crates/grtrans-transfer/tests/support/sparse_discovery_residual.rs)

A second fixture uses a dense residual Jacobian for 24 equations. As each numerical column is discovered, DLSODIS checks whether its row indices still fit in the space left after temporary vectors and history. If the array is full, the next residual callback never runs. The 648 calls cover nine capacities, six scheduled failure positions, both methods and three initialization or continuation states. Rust matched the first rejection, both required lengths and the callback count on every call. The callback failed first on 470 calls. Storage ran out before the base call on 72 and while recording a column on 106.

Run the corrected driver with `storage` to regenerate these rows. The original driver's `storage-orig` run disables failures on perturbed columns so that the incomplete native error return cannot affect the check. Its output matched on all storage-first cases and all cases with a scheduled base failure. [Storage fixture](../reference/fixtures/fortran/sparse_discovery_storage.txt)

### Failed DLSODIS initial derivative

When the caller omits the initial derivative, DLSODIS starts by solving the mass system for it. If this fails after successful sparse matrix preprocessing, packed work-array calls now return `SolverError::SparseInitialDerivative`. It distinguishes a singular mass matrix, a residual stop and a rejected trial. The error includes the `SparseWorkspace` available at that point, including the real and integer lengths, history offset and packed matrix structure. Typed sparse sources retain their existing errors. Failures during the earlier discovery callbacks have a separate diagnostic.

All 360 original-executable cases returned ISTATE = −8. They cover one, four and nine equations, all five MOSS settings, both correctors, Adams and BDF, and default or capped order. Rust matched all workspace lengths, all three offsets, every packed column pointer and row index, the number of residual evaluations, and the number of mass-matrix columns requested. The failed initial mass callback saw the original state, zero derivative and full-residual purpose. At the pinned revision the native driver interchanges two error-message branches for singularity and callback rejection. Rust uses the actual mass-solver or callback result to identify the cause. [Native dispatch](https://github.com/jadexter/grtrans/blob/c76cb11/opkdmain.f#L16106) · [Native messages](https://github.com/jadexter/grtrans/blob/c76cb11/opkdmain.f#L16382)

Link the native driver to the unmodified `odepack_aux.o` with OpenMP and run it once to regenerate the fixture. The Rust regression exercises every case both with packed arrays and through the typed source interface. [Native driver](../reference/upstream/dlsodis_initial_mass.f90) · [Fixture](../reference/fixtures/fortran/dlsodis_initial_mass.txt) · [Rust regression](../crates/grtrans-transfer/tests/sparse_initial_derivative.rs)

### Dense, banded and block initial derivative failures

`Lsodi::with_work_arrays` accepts the native real and integer workspace lengths and the order limit at initialization. A short array yields the required lengths from IWORK(17:18) before the solver calls the residual. At ISTATE=-8 the Rust error retains those lengths and the reason for failure. DLSODI reports the one-based last zero pivot from LINPACK for a dense or banded matrix. DLSOIBT reports the one-based first singular diagonal block, including a block that becomes singular during elimination. Both drivers distinguish IRES=2 from IRES=3.

The unmodified native drivers supplied 2,464 reference returns on 8 and 12 equations. The cases cover two bandwidths, three block sizes, both methods, both Jacobian choices and two order limits. On 1,232 returns the work arrays were large enough to reach the failing solve. On 1,232 returns a work array was one word short. Rust matched every status, reported length, available failure location and callback count. The fixture obtains the failure location directly from DAINVG or DAIGBT for the same inputs. For eleven nonsingular matrices the original initializers supplied 112 derivative components. A binary-exact first step lets the Rust residual observe the initial derivative before any corrector update. Every component matched on Linux with an absolute test tolerance of 2×10⁻¹⁴. A separate regression advances bounded sessions from supplied and computed derivatives.

Link the driver below with unmodified `odepack_aux.o` and OpenMP, then run it in the fixture directory to regenerate both fixtures. [Fortran driver](../reference/upstream/implicit_initial_mass.f90) · [Failure outputs](../reference/fixtures/fortran/implicit_initial_mass.txt) · [Successful solves](../reference/fixtures/fortran/implicit_initial_solutions.txt) · [Rust regression](../crates/grtrans-transfer/tests/fixed_initial_derivative.rs)

### Standalone blackbody and density coefficients

`grtrans_physics::emissivity` exposes `rhoemis`, `bbemis`, `fbbemis` and `fbbpolemis`. Each accepts a batch of samples and writes all eleven transport coefficients per sample. For density emission the intensity coefficient equals density times redshift. For an unpolarized blackbody it equals the Planck intensity. The color-corrected variant evaluates the Planck intensity at the scaled temperature and applies the inverse fourth power of the color factor. The polarized variant also interpolates the angular intensity and fractional linear polarization from the supplied Chandrasekhar table or the bundled table. Both the standalone and camera paths expose the upstream assignment of 1.8 to the caller’s polarized color factor.

The same driver compiled against `emis.f90` and `emis_old.f90` produced identical files. The 180 samples cover three input color factors, signed density and redshift, zero temperature, the Rayleigh–Jeans switch and the high-frequency tail. Starting the output buffer with a nonzero sentinel tests all eleven assignments. Rust matched all 1,980 coefficients on x86-64 Linux, including the classification of undefined inputs. The fixture tests the standalone color-corrected blackbody function in both Fortran modules. The native camera dispatch at c76cb11 contains no EFBB branch. Rust continues to provide its FBB camera mode.

To regenerate, compile and link the driver against the active GRTRANS library and run beside its `ch24_vals.txt`. For the historical comparison, compile `emis_old.f90` in a separate module directory and link its object in place of `emis.o`. Both runs write `blackbody_coefficients.txt`. [Native driver](../reference/upstream/blackbody_coefficients.f90) · [Reference values](../reference/fixtures/fortran/blackbody_coefficients.txt) · [Rust regression](../crates/grtrans-physics/tests/blackbody_coefficients.rs)

### Standalone analytic plasma profiles

The two native drivers sample local quantities before ray tracing or radiative transfer. Rust matched every finite value from the bounds-checked x86-64 GNU Fortran build and reproduced every native NaN. The maximum scaled difference from a second build using the existing camera-library objects was 1.39×10⁻⁷. The Rust tests allow 4×10⁻⁷ for POWERLAW and SARIAF, 3×10⁻⁷ for SPHACC, and 3×10⁻¹⁴ for TOY, using |Rust − Fortran| / max(1, |Fortran|).

| Model | Native inputs and outputs |
| --- | --- |
| POWERLAW and SARIAF | Five parameter sets per model include default values, all arguments supplied, partial overrides and a reset. In Rust, struct update syntax with `..Default::default()` supplies omitted fields. The 3,360 sampled values cover the seven local plasma and velocity quantities at three spins, including points just inside and outside the POWERLAW angular cut and both SARIAF density prescriptions. The BL06 prescription can produce NaN on the exact pole. The Python f2py compatibility interface preserves its own default-argument convention. |
| SPHACC | All 1,918 stored table entries match after conversion to native default REAL. The density, field, temperature and radial velocity match at 165 points in forward and reverse order, including both endpoints of the shared interval. Rust caches the two rounded coordinate grids and follows Fortran's mixed-precision interpolation. Beyond this interval the original can index outside a table. Rust extrapolates along its nearest edge interval. |
| TOY | Three parameter sets cover 72 density and angular-momentum outputs, including the strict density cutoff, poles, signed rotation and invalid cylindrical radii. These local values precede the separate magnetic-vector conventions in the camera. |

To regenerate the fixtures, set `upstream` to the c76cb11 source directory and `drivers` to this repository’s `reference/upstream` directory. Run these commands in an empty build directory. Initializing local integers sets the starting guess for the native temperature bracket search.

```sh
gfortran -O0 -fcheck=bounds -finit-integer=0 -I"$upstream" -c \
  "$upstream/phys_constants.f90" "$upstream/interpolate_aux.f" "$upstream/interpolate.f90" \
  "$upstream/fluid_model_powerlaw.f90" "$upstream/fluid_model_sariaf.f90" \
  "$upstream/fluid_model_sphacc.f90" "$upstream/fluid_model_toy.f90"
gfortran "$drivers/analytic_profiles.f90" fluid_model_powerlaw.o fluid_model_sariaf.o phys_constants.o -o analytic
gfortran "$drivers/spherical_toy_profiles.f90" fluid_model_sphacc.o fluid_model_toy.o \
  interpolate.o interpolate_aux.o phys_constants.o -o spherical
./analytic
./spherical
```

[POWERLAW and SARIAF driver](../reference/upstream/analytic_profiles.f90) · [SPHACC and TOY driver](../reference/upstream/spherical_toy_profiles.f90) · [Rust comparisons](../crates/grtrans-physics/tests/analytic_profiles.rs)

### Electron heating and snapshot unit conversion

The Rust `electron_heating` module exposes six single-cell prescriptions from `fluid.f90`. The camera paths for HARM-family and KORAL-family snapshots use the same functions. The native driver evaluates arrays of cells.

| Routine | Inputs and result |
| --- | --- |
| `monika_e` | Uses gas pressure and field in simulation units to obtain the proton-to-electron temperature ratio. |
| `monika_e_orig` | Uses mass density, the temperature input and the Heaviside–Lorentz field for the CGS ratio. |
| `charles_e` | Uses the CGS prescription and the two temperature sums Tp + Te and Tp + 2Te to return electron temperature in kelvin. |
| `ressler_e` | Converts electron entropy and density to electron temperature in kelvin. |
| `werner_e` | Returns the electron heating fraction from the field and density. |
| `nonthermale_b2` | Computes nonthermal electron density where B²/rho strictly exceeds one. |

The original `beta_trans` and nonthermal `p2` arguments have no effect at c76cb11. Rust takes the inputs that enter each formula. Reference cases cover both sides of the magnetic cutoff, signed and zero fields, low and high plasma beta, and invalid thermodynamic inputs. Across 432 values the maximum absolute difference divided by max(1, |reference|) was 4.34×10⁻¹⁶. All 32 nonfinite outputs had matching classifications. [Fortran driver](../reference/upstream/electron_heating.f90) · [Heating values](../reference/fixtures/fortran/electron_heating.txt)

`mb09::convert_fluidvars` and `thickdisk::convert_fluidvars` return thermal electron density, nonthermal electron density, magnetic field and temperature in CGS units. All 532 finite outputs matched exactly on Linux, and all 44 nonfinite outputs agreed in classification. At zero density the native unit conversion divides by zero. These standalone functions preserve the resulting undefined values. The camera conversion sets exterior vacuum field, temperature and nonthermal density to zero. The test exercises both interfaces. Regenerate both fixtures by linking the driver above with the unmodified GRTRANS library and running it in an empty output directory. [Conversion values](../reference/fixtures/fortran/thickdisk_mb09_conversion.txt) · [Rust regression](../crates/grtrans-physics/tests/electron_heating.rs)

### Standalone 2D HARM coordinates

`harm::grid_coordinates` converts Boyer–Lindquist radius and polar angle to the radial and polar simulation coordinates. Supply a positive radius, a physical polar angle in [0, π], and the slope `h` from the dump. `harm::polar_residual` exposes the original inverse-map equation. `harm::grid_vector_to_ks` converts the radial and polar components of a contravariant four-vector, preserving its time component, azimuthal component and assigned metric. Pass `None` for the original default slope of 0.3. The camera and standalone reader use the same transforms.

Nine points at each of five slopes cover both hemispheres, points close to either pole and both sides of the equator. On x86-64 Linux all 45 double-precision residuals, 90 single-precision coordinates and 360 transformed vector components matched the original. All 900 metric entries were preserved. The test allows absolute differences of `1e-15` for the residuals and `2e-6` for coordinates and vector components.

At the exact south pole, π rounded to f32 exceeds the upper root bracket by about `8.74e-8`. The original prints a bracket error and stops. Rust returns the physical boundary value `x2 = 1` for that representable input. To reproduce, link the driver to the HARM module and its dependencies from the reference build. Run it without arguments for the fixture and with `--south-pole` for the original boundary diagnostic. [Fortran driver](../reference/upstream/harm_coordinates.f90) · [Fixture](../reference/fixtures/fortran/harm_coordinates.txt) · [Rust comparison](../crates/grtrans-physics/tests/harm_coordinates.rs)

### Standalone camera storage and output

Use `Image::camera` to allocate an image with Stokes channels followed by any extra diagnostics. `save_pixel` accepts a zero-based pixel index, an (alpha, beta) pair and the complete channel vector. Saving the same pixel twice replaces both arrays at that index. Rust initializes unsaved positions to zero. The original leaves those positions undefined. Drop the image to release it, or call `release_pixels` to keep its dimensions.

Both frame writers accept an output stream. Set `first` on the first frame of a new file and append subsequent frames. FITS stores the first frame’s positions in the primary HDU and each frame’s values in an image extension. The sequential binary format stores each frame’s positions and values in little-endian records with four-byte length markers. `write_raytrace_camera` accepts optional per-frame keywords as a slice. `kwrite_raytrace_camera` also writes the input parameters to FITS. Binary stores only the supplied keyword values.

The native comparison uses 3×2, 2×3 and 1×4 frames, scalar and four-Stokes output, and one extra channel on the first and last frames. It saves pixels in reverse order, overwrites one per frame and varies the keyword count from zero to three. Both native writers produced the same 544-byte binary file. The Rust writers reproduced that file and both complete FITS outputs (23,040 and 31,680 bytes), including negative zero, keyword ordering, string padding and image data.

To regenerate in an empty directory, compile the pinned `fits.f90` and `camera.f90` with GNU Fortran, then link the driver with both objects and CFITSIO. Run the resulting executable there. The two binary outputs should have identical SHA-256 hashes. [Native driver](../reference/upstream/camera_output.f90) · [Fixture hashes](../reference/fixtures/fortran/manifest.json) · [Rust comparison](../crates/grtrans/tests/camera_storage.rs)

### PHATDISK local flux tables

The standalone comparison uses spins −0.875, 0 and +0.875, with 12, 16 and 20 radial nodes, respectively. It covers 82 width and frequency coordinates, 48 thin-disk radii, and the temperature, orbital angular velocity and Krolik correction at each radius. The first two disks have seven and eight frequencies. The last has one. The test samples the spectrum at grid nodes and between nodes, checks 432 interpolated fluxes, and releases and rebuilds the tables. Native logarithms give undefined Krolik corrections at some inner radii. The native disk uses its temperature floor there.

The library retains double precision in the generated flux table and rounds to single precision when returning a sampled spectrum, following the upstream declarations. The trapezoidal sum uses double precision and passes through a single-precision temporary before entering the flux normalization. Rust and the bounds-checked GNU Fortran build agreed exactly on all 232 flux-table entries and all 432 interpolated fluxes on x86-64 Linux. The comparison allows 4×10⁻⁷ relative error for the width and frequency grids and 3×10⁻⁵ for fluxes across compiler and math-library builds, with one single-precision subnormal of absolute allowance for the interpolated flux. The two 3×3 polarized camera regressions and the 100×100 scalar camera also pass.

To regenerate, apply the repository’s namelist declaration compatibility edit, compile the original disk, Kerr, four-vector, interpolation, math and constants modules with GNU Fortran at `-O0 -fcheck=bounds`, and link the driver with those objects. Run it in an empty directory. It writes the input deck and `phatdisk_profiles.txt`. The comparison covers the interior of the radial table. [Native driver](../reference/upstream/phatdisk_profiles.f90) · [Reference values](../reference/fixtures/fortran/phatdisk_profiles.txt) · [Rust comparison](../crates/grtrans-physics/tests/phatdisk_profiles.rs) · [Camera tests](../crates/grtrans/tests/reference_phatdisk.rs)

### FFJET snapshot and local plasma

`ffjet::read_ffjet` reads the original square grid from five sequential records. The camera and standalone API use the same reader. Both four-byte marker byte orders, chained subrecords and trailing record fields are supported. The reader preserves both auxiliary columns. The native format supplies no pressure array. Rust initializes pressure to zero and callers can supply it before sampling. The comparison uses a known pressure at every cell to exercise its interpolation. The separate native allocator sizes coordinate and fluid arrays independently. Optional azimuth storage follows the coordinate count and both auxiliary arrays follow the fluid count.

The reference uses a generated 5×5 grid and samples 12 positions at each of three spins. Points include both hemispheres, the inner radial boundary and extrapolation in polar angle. The reference stays within the range where the original radial lookup has valid neighbors. Rust bounds that lookup to the end intervals. Both four-vectors carry the metric evaluated at single-precision coordinates. All 325 stored field values and all 1,116 sampled quantities and metric entries agreed exactly with the bounds-checked Linux Fortran build in each byte order. The tests allow a scaled difference of 5×10⁻⁶ for sampled values across math libraries. On the distributed FFJET file the 100×100 four-Stokes image had a relative error of 3.70×10⁻⁵.

To regenerate, compile the driver with the pinned jet, Kerr, interpolation and four-vector modules. Use the repository’s namelist declaration compatibility edit with GNU Fortran. Run in separate output directories with `GFORTRAN_CONVERT_UNIT=little_endian` and `big_endian`, compiling the second writer with `-fmax-subrecord-length=7`. Both produce the same text reference. Each writes its own `ffjet_grid.dat`. The checked-in binary files identify the byte order in their names. [Native driver](../reference/upstream/ffjet_profiles.f90) · [Reference values](../reference/fixtures/fortran/ffjet_profiles.txt) · [Rust regression](../crates/grtrans-physics/tests/ffjet_profiles.rs)

### Surface camera and driver entry points

For a sampled surface the native driver first transposes the emitted Stokes vector into the intensity output. With extra diagnostics enabled it then applies Chandrasekhar’s angular intensity and polarization degree to the emissivity. The saved image and the emissivity in `geodebug.out` therefore represent different stages. The diagnostic Stokes I for the last selected pixel in the reference deck is 15.43610638. The previous Rust diagnostic reported 20.35331843 there. The saved camera intensity matched before and after the correction. A local `ch24_vals.txt` supplies the atmosphere when present. Rust otherwise uses the bundled table.

The standalone native driver tests scalar and four-Stokes intensity copies into padded arrays and surface polarization at four redshifts and screen positions. It compares 35 copied or preserved slots and 28 rotation, angle and emission values. The end-to-end test runs the CLI without arguments in a directory containing `files.in`. The 3×4 single-frequency THINDISK deck produced a 708-byte camera file identical to the original on x86-64 Linux. All 132 saved Stokes and diagnostic values are compared to a relative tolerance of 4×10⁻⁶. The test also compares the four saved intensities and four transformed emissivities in the last pixel’s debug output. It excludes the uninitialized native scalar optical-depth and header normalization values.

For the CLI reference, put the [surface deck](../reference/upstream/surface_camera.in) in an empty directory as `surface.in` alongside the original `ch24_vals.txt`. Write `&files ifile='surface.in', ofile='surface.dat' /` in `files.in` and run the pinned executable with `OMP_NUM_THREADS=1`. The legacy caller and callee declare different filename widths, so some builds append padding to the camera filename. Use its sequential binary records as the reference. The eight debug rows, numbered from one, are 29, 31, 42, 32, 37, 38, 39 and 40. For the local routines, link the standalone driver with the native GRTRANS library and run beside the atmosphere table. [Native local driver](../reference/upstream/surface_transfer.f90) · [Local reference values](../reference/fixtures/fortran/surface_transfer.txt) · [CLI and library regression](../crates/grtrans/tests/surface_transfer.rs)

The separate Python comparison exercises four cameras through the original positional argument interface. The native driver checks the Stokes, position and frequency array shapes after `grtrans_main` and verifies all three allocations are released by `del_pgrtrans_data`. The Python test checks those arrays before the first call and after cleanup, then makes subsequent camera calls. [Native array lifecycle](../reference/fortran/test_pgrtrans_api.f90) · [Python regression](../tests/python/test_pgrtrans_api.py)

### Local plasma conversion and POWERLAW heating

The original POWERLAW converter passes the stored density as the pressure argument to the electron-heating routine. It divides the stored temperature by one plus the resulting proton/electron temperature ratio. The original 200×200 image uses `gmin=1`, which gives the same ratio in the low- and high-beta limits. The new 4×4 polarized camera uses `muval=0.25`, `gmin=8` and `fbeta=0.0001` to distinguish the two limits. It exercises the full path from the input deck through the plasma and polarized synchrotron models to LSODA.

On this deck, using the stored temperature in the beta calculation produced a 60.3% relative error in Stokes I and a 28.2% error in Q. With the native density argument, the written I and Q match exactly on Linux. The relative errors are 8.63×10⁻⁸ in U and 3.11×10⁻⁹ in V, compared per Stokes component as the sum of absolute pixel differences divided by the sum of absolute reference pixels. The test allows 10⁻⁴ in each component on this deck. A twelve-camera sweep uses `gmin` values 1, 8 and 15 and `fbeta` values 0.0001, 0.01, 1 and 10. The largest relative Stokes I error across the sweep was 5.68×10⁻⁵. The largest error in any component was 2.46×10⁻⁴ in Stokes U. The other eleven cameras use a per-component tolerance of 10⁻³.

The local driver checks FFJET, THINDISK, NUMDISK, SPHACC, SARIAF, HOTSPOT, SCHNITTMAN, TOY and POWERLAW. Twelve cells and three source parameter sets exercise density and field scaling, signed fields, collocated zeros and independently varied density and temperature. A bit mask identifies which outputs each original routine assigns. The regression compares all 1,008 defined outputs with relative tolerance 10⁻¹³. HOTSPOT leaves temperature undefined. SCHNITTMAN leaves temperature and nonthermal density undefined. TOY leaves nonthermal density undefined. Rust sets those temperatures to zero and uses thermal density for the unspecified SCHNITTMAN and TOY nonthermal component.

To regenerate the local comparison, link the driver with the pinned GRTRANS library and run it in an empty directory. Run `python3 reference/upstream/powerlaw_heating_camera.py /path/to/grtrans powerlaw_heating_camera.txt` to regenerate all twelve cameras from the deck. The script reads the final record of each sequential file, containing 64 single-precision samples in pixel-major, Stokes-fastest order. [Local Fortran driver](../reference/upstream/analytic_conversions.f90) · [Rust comparison](../crates/grtrans-physics/tests/analytic_conversions.rs) · [Camera deck](../reference/upstream/powerlaw_heating.in) · [Reference Stokes values by pixel](../reference/fixtures/fortran/powerlaw_heating_camera.txt)

### ODEPACK vector operations

The standalone Rust functions in `grtrans_transfer::odepack::blas` implement the bundled DAXPY, DCOPY, DDOT, DSCAL, IDAMAX and DNRM2. The vector length counts selected entries. The signed increment indexes the backing slice. On a negative increment traversal starts at the highest selected index. Zero increments repeatedly reference the same entry. DNRM2 requires a positive increment on nonempty vectors. IDAMAX returns a one-based logical index and returns zero for an empty vector. Invalid storage returns an error before a destination is changed.

The native regression covers 56 length and stride combinations including lengths around the Fortran loop-unrolling boundaries. All 4,144 comparisons of updated buffers, dot products and logical indices matched exactly on x86-64 Linux. All 21 finite norms also matched, including values of order 10⁻²⁹⁸ and 10²⁹⁹. The regression permits 10⁻¹⁵ relative error for positive norms and checks exact zero separately. Six additional cases reproduce native NaNs for the sampled nonfinite inputs. The Krylov solvers use the same norm implementation. To regenerate, compile the driver with `opkda2.f` from c76cb11 using `gfortran -O0 -std=legacy -fcheck=bounds` and capture standard output. [Native driver](../reference/upstream/odepack_blas.f90) · [Rust regression](../crates/grtrans-transfer/tests/odepack_blas.rs) · [Reference results](../reference/fixtures/fortran/odepack_blas.txt)

### ODEPACK dense and banded LINPACK

Use `grtrans_transfer::odepack::linpack` to factor and solve a column-major dense or banded matrix using the same numerical kernels as the Rust ODEPACK drivers. DGEFA and DGBFA return one-based pivot rows and INFO, including the last zero pivot on a singular matrix. DGESL and DGBSL accept those factors and a mutable right-hand side. Set `transpose=true` to solve Aᵀx=b. A dense column has stride `lda ≥ n`. In band storage the zero-based diagonal row is `ml+mu`, and `lda ≥ 2*ml+mu+1` leaves room for fill from pivoting. The checked solve returns an error for singular factors or invalid pivot rows before modifying the right-hand side.

A native driver tests 168 matrices of order 1, 3, 5 and 7, including asymmetric bandwidths, padded columns, pivots below the diagonal and 56 singular cases. Every pivot and INFO value matched Fortran. All 5,499 factor-buffer values, including fill rows and padding, matched on x86-64 Linux. All 768 entries for the ordinary solves and 768 for the transposed solves also matched, including the two guard entries after each right-hand side. The regression allows a scaled error below 5×10⁻¹³ on numeric outputs and requires exact pivot and status values. To regenerate, compile the driver with the pinned `opkda2.f` using `gfortran -O0 -std=legacy -fcheck=bounds` and capture standard output. [Native driver](../reference/upstream/odepack_linpack.f90) · [Rust regression](../crates/grtrans-transfer/tests/odepack_linpack.rs) · [Reference results](../reference/fixtures/fortran/odepack_linpack.txt)

### Synchrotron fits and Faraday rotation

Rust now evaluates the three fitted constants in the modified Shcherbakov G(X) function at the Fortran literal precision. Both thermal models use this function to calculate the Faraday rotation coefficient ρᵥ. The comparison includes 16 frequency and temperature pairs surrounding a zero of ρᵥ, at dimensionless electron temperatures 1, 2, 4 and 8, field strength 31 G, electron density 10⁶ cm⁻³ and pitch angle 0.67 radians. At frequencies 0.001% and 0.1% to either side of the zero, all 32 rotation coefficients from the two models matched on x86-64 Linux. The earlier Rust build differed by up to 3.42% in this small coefficient. Across the other 320 coefficient entries the largest relative difference was 6.33×10⁻¹⁶.

The separate fit tests compare 410 thermal values, 82 binned values and 192 power-law factors. They include the zero-frequency limits, the transition at X=120, both sides of the binned absorption floor and the cutoff at X=1000. They also exercise power-law table selection at p=3.2 and p=5 and equal or reversed frequency bounds. The thermal fits and power-law table values matched exactly on Linux. The maximum finite relative difference for the binned fits was 1.84×10⁻¹⁶. Nonfinite limits are checked explicitly. The tests allow 2×10⁻¹² relative error on finite fit values and ordinary coefficients, and 5×10⁻⁸ for ρᵥ near cancellation.

Run `python reference/upstream/synchrotron_fits.py /path/to/grtrans` with GNU Fortran to regenerate the fixture. The script verifies the pinned source checksum and copies each internal routine body into a callable module without changing its arithmetic. The rotation comparisons call the original public routines directly. [Native build script](../reference/upstream/synchrotron_fits.py) · [Cases](../reference/upstream/synchrotron_fits.f90) · [Rust regression](../crates/grtrans-physics/tests/synchrotron_fits.rs)

### Orbiting hotspot fluid samples

SCHNITTMAN computes its Gaussian density in single precision and sets it to zero at a distance of four spot widths. The public fluid routine also rounds intermediate angular velocities and magnetic-field normalization to the original precision. At one sampled cutoff the previous port returned a density of 0.00033546 where Fortran returned zero. The test includes a large orbital phase to exercise rounding before the trigonometric functions. The model's density is a unit Gaussian in the original calculation. Its initialization accepts the upstream `n0spot` argument.

HOTSPOT uses the Broderick–Loeb prescription and advances its orbital clock in the opposite direction. Its fluid wrapper uses the original rounded azimuth offset and spin before calling the double-precision local routine. The standalone routine attaches the sampled Boyer–Lindquist metric to each returned spot-frame position.

The native driver samples both models at three spins, four orbital times and twelve ray locations. It includes prograde and retrograde spin, the Gaussian boundary, a sample at radius 2.05, and points near the hotspot centre. All 2,880 Schnittman outputs and all 3,456 Broderick–Loeb outputs matched the bounds-checked GNU Fortran 14 build on x86-64 Linux, including both four-vectors and their metric. The regression allows 2×10⁻⁶ scaled by max(1, |reference|). To regenerate, link the driver against the pinned GRTRANS fluid modules compiled with `-O0 -fcheck=bounds` and run it in an empty directory. [Native driver](../reference/upstream/hotspot_fluid.f90) · [Rust regression](../crates/grtrans-physics/tests/hotspot_fluid.rs) · [Fixture](../reference/fixtures/fortran/hotspot_fluid.txt)

### HARM-family CGS conversion

The native driver calls the standalone unit conversion, the magnetization cutoff, and each model’s plasma conversion directly. Six cells cover vacuum, positive and negative field, signed pressure, and magnetic energy below, at and above the nonthermal threshold. Two mass and accretion rates, two magnetization cutoffs, and six minimum Lorentz factor settings exercise the thermal, mixed heating, and entropy prescriptions. Each model returns thermal and nonthermal number density, magnetic field, and electron temperature. The separate cutoff comparison includes exact equality, negative field, and zero field at zero density.

On x86-64 Linux all 1,122 finite outputs matched GNU Fortran 14 exactly and all 90 NaNs occurred at the same positions. The regression allows a relative difference of 2×10⁻¹² for nonzero finite values. In the original HARM model, the default accretion rate is a single-precision constant assigned to a double. Preserving that rounding corrected a relative error of 8.69×10⁻⁹. These local cell comparisons use generated inputs. Snapshot and image comparisons are listed separately in the README.

The [regeneration command](../README.md#reproducing-the-fortran-reference) compiles the [native driver](../reference/upstream/harm_plasma.f90) and writes the [fixture](../reference/fixtures/fortran/harm_plasma.txt). Run `cargo test --release -p grtrans-physics --test harm_plasma` for the [comparison](../crates/grtrans-physics/tests/harm_plasma.rs).

### KORAL plasma and electron bins

The KORAL converter returns thermal and nonthermal electron number density, magnetic field and electron temperature. The camera obtains its point-major electron bins from `Fluid::bin_densities_cgs`. KORAL already supplies the bins in CGS units, so the conversion widens them to double precision. The independent stored bins retain their values across density scaling, the magnetization cut and the disk/jet masks. The named KORALNTH file loader uses the ordinary KORAL conversion, as in upstream. A caller supplying the numerical KORALNTH model identifier now receives that conversion too.

The native driver compares five cells, three temperature settings, two scale factors, and the original full, disk, top-jet and bottom-jet selection modes. It exercises disk samples just below, at and above the Bernoulli cut. For the jet samples it supplies Bernoulli values above the threshold, where outputs are independent of the uninitialized upstream magnetization. The full-volume reference also applies to the KORAL and KORALNTH identifiers when the same plasma arrays are supplied. All 1,260 comparisons matched on x86-64 Linux. The test requires exact zeros and allows a relative difference of 2×10⁻¹² for nonzero finite values.

For jet samples below the Bernoulli threshold, Rust computes magnetization from the cell before applying the cutoff. For temperature settings in the interval 0 ≤ `gmin` < 1 the original leaves the temperature unassigned, and Rust uses the stored temperature. The local parity counts cover the defined branches. [Masked camera comparisons](#three-dimensional-koral) · [Native driver](../reference/upstream/koral_plasma.f90) · [Reference cells](../reference/fixtures/fortran/koral_plasma.txt) · [Rust comparison](../crates/grtrans-physics/tests/koral_plasma.rs)

### Power-law emission parameters

The camera first computes the source parameters in double precision. In both Fortran emission modules the per-point minimum Lorentz factors, upper cutoff and slope pass through the single-precision `emis_params` object before being stored for use in the coefficients. Rust now applies the same rounding in `Emis::set_synchpl_model`, including values derived from the thermal tail. The source model itself retains its double-precision values.

The native driver runs the scalar and polarized power-law selectors with three slopes, three upper cutoffs, and seven pointwise lower cutoffs, including two exact half-ULP cases. The active and historical modules produced identical files. Rust matched all 126 stored values exactly. For example, a supplied slope of 2.000000089 becomes 2, and a cutoff of 1234567.89 becomes 1234567.875 before coefficient evaluation. A separate [4×4 POWERLAW deck](../reference/upstream/powerlaw_parameters.in) with polarized power-law emission uses a slope of 3.2718281828459. Compared with the original executable, the summed absolute error divided by the summed absolute reference intensity was 6.91×10⁻⁷ for I, 1.39×10⁻⁶ for Q, 2.91×10⁻⁶ for U and 5.07×10⁻⁷ for V on Linux. The regression allows 10⁻⁵ in each Stokes component. Regenerate with `python reference/upstream/powerlaw_heating_camera.py /path/to/grtrans result.txt --deck reference/upstream/powerlaw_parameters.in`. [Fortran driver](../reference/upstream/powerlaw_parameters.f90) · [Fixture](../reference/fixtures/fortran/powerlaw_parameters.txt) · [Rust comparison](../crates/grtrans-physics/tests/powerlaw_parameters.rs)

### ODEPACK method coefficients and dense output

`Method::write_coefficients` fills the native DCFODE polynomial and local error-test tables. Each Rust row corresponds to a column of the Fortran array. Adams fills orders 1–12 and BDF fills orders 1–5. Switching methods preserves the caller’s other entries.

`HistoryStep::derivative` evaluates DINTDY on a column-major history, such as the YH block of a saved workspace. Supply the current mesh time, the current step used to scale the history, the last successful step, the current order, and the original column stride. The output slice gives the number of active equations. This supports continuations with fewer equations than the solver started with. A derivative order outside 0 through the current order and a time outside the permitted interval return distinct errors and preserve the output buffer. `OdeSession::derivative` uses the same polynomial evaluation on a live session.

The native regression switches BDF → Adams → BDF in prefilled tables. It compares every slot after each call, including unmodified padding. For synthetic histories of orders 1–12 it uses two active equations in four-row storage, both integration directions, different current and last step sizes, and floats on either side of the interval boundaries. All 576 table entries and 2,160 valid derivative values matched GNU Fortran 14 exactly on x86-64 Linux. All 432 invalid-order and 540 out-of-interval calls preserved the output and returned the expected status. The derivative test allows an absolute difference divided by max(1, |reference|) below 2×10⁻¹⁴. The live DLSODA reference exercises interpolation after accepted steps. [Native driver](../reference/upstream/odepack_history.f90) · [Standalone comparison](../crates/grtrans-transfer/tests/odepack_history.rs) · [Solver session comparison](../crates/grtrans-transfer/tests/odepack_session.rs)

From the Rust repository, set `upstream` to an absolute path to c76cb11. To reproduce with GNU Fortran:

```sh
gfortran -O0 -std=legacy -fopenmp -fcheck=bounds -I"$upstream" "$upstream/odepack_aux.f" reference/upstream/odepack_history.f90 -o /tmp/grtrans-odepack-history
/tmp/grtrans-odepack-history > /tmp/grtrans-odepack-history.txt
cmp /tmp/grtrans-odepack-history.txt reference/fixtures/fortran/odepack_history.txt
```

### ODEPACK error weights and weighted norms

The `odepack::norms` module exposes DEWSET, DVNORM, DMNORM, DFNORM and DBNORM. A one-element tolerance slice supplies the same tolerance for every equation. A full-length slice supplies per-equation values. DEWSET returns relative tolerance times the absolute state plus absolute tolerance. The drivers take the reciprocal before passing weights to their norm routines. DVNORM computes the weighted root-mean-square value. The automatic switching driver uses the weighted maximum DMNORM. The dense and banded Jacobian paths use the corresponding maximum row sum after weighting. DBNORM reads compact columns with the diagonal in zero-based row MU and accepts additional column padding.

The native test uses orders 1, 3, 5, 7 and 9, all four tolerance modes, zero and signed state values, unequal component weights, every valid pair of upper and lower bandwidths, and both minimal and padded storage. Padding is filled with a large sentinel to expose accidental reads. All 1,131 finite values matched the pinned Fortran on x86-64 Linux. Four weighted RMS comparisons overflowed during squaring in both implementations. The finite nonzero results have a relative test tolerance of 2×10⁻¹⁴. [Fortran driver](../reference/upstream/odepack_norms.f90) · [Reference values](../reference/fixtures/fortran/odepack_norms.txt) · [Rust comparison](../crates/grtrans-transfer/tests/odepack_norms.rs)

To regenerate, use the [coefficient and history build command](#odepack-method-coefficients-and-dense-output) with `odepack_norms.f90` as the driver and compare its standard output with `odepack_norms.txt`.

### Geokerr polar motion

The standalone reference compares symmetric and asymmetric polar roots, initial and terminal polar integrals, turning counts and sampled cosines. Inputs include both spin signs, both hemispheres, equator crossings, signed zero, and points at the ends of the permitted polar range. The Rust root calculation now preserves the Fortran SIGN convention for negative zero. This matters in the standalone asymmetric-root calculation where the initial cosine selects a hemisphere.

For rays starting exactly at their first turning point, Rust counts the turn even at zero distance. The original uses a floating-to-integer conversion of a nonfinite quotient for this case. Rust handles it explicitly and agrees with GNU Fortran 14 at both optimization levels tested. Counts and sample grids above 2²⁴ also exercise the original single-precision integer conversions. These stress cases test arithmetic and do not require allocating a camera of that size.

The regression also covers seven Jacobi complementary parameters including the hyperbolic and circular limits, the inverse hyperbolic secant near zero and one, and Gauss–Legendre rules of orders 1, 2, 7, 16 and 33 on ascending, descending and zero-length intervals. `gauleg_into` accepts larger caller-owned buffers and preserves their trailing entries. Of 3,014 values, all 3,013 finite results were exact on x86-64 Linux and both implementations returned NaN for the out-of-domain secant. The bounds-checked and optimized native builds agreed across the fixture. The Rust comparison allows an absolute difference divided by max(1, |reference|) below 2×10⁻¹³. [Native driver](../reference/upstream/geokerr_polar.f90) · [Rust regression](../crates/grtrans-geodesics/tests/polar_motion.rs)

To regenerate from the Rust repository, set `upstream` to the absolute path of c76cb11:

```sh
gfortran -O0 -std=legacy -ffixed-line-length-132 -fcheck=bounds "$upstream/geokerr_wrapper.f" reference/upstream/geokerr_polar.f90 -o /tmp/grtrans-polar-motion
/tmp/grtrans-polar-motion > /tmp/grtrans-polar-motion.txt
cmp /tmp/grtrans-polar-motion.txt reference/fixtures/fortran/geokerr_polar.txt
```

### Geokerr camera initialization

The native comparison covers standard modes 1 and 2 on rectangular and circular grids. It exercises both poles, signed equatorial inclinations, an inclined observer, single- and multi-sample rays, and spins below and at the small-spin cutoff. The native initializer evaluates the horizon and the first pixel before applying that cutoff. Its equatorial turning flag also distinguishes positive and negative zero. Two ten-sample rays trace that distinction through the radial solver. One returns the native invalid-radius sentinel throughout and the other takes radial case 5.

On x86-64 Linux the original bounds-checked executable and Rust agreed exactly on 11,648 defined outputs from 224 camera configurations and all 140 sample fields on the two rays. The tests allow a difference divided by max(1, |reference|) below 2×10⁻¹⁴ for camera values and 2×10⁻⁹ for ray histories. Mode 1 leaves the final polar cosine and polar-turn flag untouched. Mode 2 leaves the final inverse radius and radial-turn flag untouched. The test uses sentinels to identify these fields and excludes them from the camera totals. The separate [prompt-reader regression](../tests/python/test_geokerr_prompt.py) covers input mode 99.

For circular cameras with more rings than ray samples, the original indexes two work arrays beyond their declared length. The reproducer changes only their dimension from the sample count to the ring count in a temporary copy and requires identical output on the 224 shared cases. Under that correction, all 3,472 defined outputs for 56 additional single-sample circular cameras matched Rust exactly. The fixture marks these configurations as `resized`. [Reference generator](../reference/upstream/geokerr_camera.py) · [Native driver](../reference/upstream/geokerr_camera.f90) · [Rust regression](../crates/grtrans-geodesics/tests/camera_initialization.rs)

To reproduce with GNU Fortran and compare the generated records:

```sh
python3 reference/upstream/geokerr_camera.py /path/to/grtrans-c76cb11 /tmp/geokerr_camera.txt
cmp /tmp/geokerr_camera.txt reference/fixtures/fortran/geokerr_camera.txt
```

### Repeated radial roots and Schwarzschild pole crossings

PHIFNKERR and TFNKERR are the azimuth and coordinate-time contributions used when two roots of the radial cubic coincide. The reference calls both functions over three root pairs, five spins and three angular momenta. It includes forward, reversed and zero-length intervals, endpoints approaching a repeated root from below, and endpoints exactly at that root. The arguments test the formulas directly. The Schwarzschild photon sphere supplies the root pair (−1/6, 1/3).

Of 1,800 return values, all 1,440 finite results matched exactly on x86-64 Linux. At the singular endpoint both implementations returned the same signed infinity on 348 calls and NaN on 12. The Rust tests allow a finite absolute difference divided by max(1, |reference|) below 3×10⁻¹².

A separate test follows two zero-angular-momentum Schwarzschild rays across the pole with spins supplied as +0.0 and −0.0. The original records the radial azimuth contribution as −π and +π respectively after the turn. This is the same direction modulo a full revolution, but it gives a different unwrapped azimuth history. Rust now preserves the sign bit here. All turn flags, radial case numbers and seven numerical outputs at each of ten samples agreed exactly on Linux. The numerical absolute tolerance is 3×10⁻¹⁰. The bounds-checked and optimized Fortran builds produced identical records. [Native driver](../reference/upstream/geokerr_critical.f90) · [Rust comparison](../crates/grtrans-geodesics/tests/geokerr_critical.rs)

To reproduce, use the [polar-motion build command](#geokerr-polar-motion) with `geokerr_critical.f90` as the driver and compare its standard output with `reference/fixtures/fortran/geokerr_critical.txt`.

### Emission frame and optical depth

The reference uses five ray samples with independent Stokes emission, absorption and Faraday coefficients. It checks the Q/U rotation, invariant emissivity and absorption, intensity-only redshift powers −3, 0 and 3, and the cumulative optical depths of all seven polarized transfer columns. Both scalar and polarized data use a descending path with a repeated coordinate, including zero and negative transfer coefficients. Signed redshifts in the test exercise the algebra.

The volume-emission transformation multiplies emissivity by the redshift twice in sequence. Squaring a large or small redshift first can overflow or underflow even when the transformed emissivity is finite. Two stress cases exercise both limits. All 367 fixture fields matched the original on x86-64 Linux, including the eight depth-column identifiers. The finite nonzero comparisons use a relative tolerance of 5×10⁻¹⁴. [Native driver](../reference/upstream/emis_frames.f90) · [Rust comparison](../crates/grtrans/tests/emis_frames.rs)

With the module files and archive from the upstream `make libgrtrans` build in `upstream`, regenerate from the Rust repository:

```sh
gfortran -fopenmp -I"$upstream" reference/upstream/emis_frames.f90 "$upstream/libgrtrans.a" -o /tmp/grtrans-emis-frames
/tmp/grtrans-emis-frames > /tmp/emis_frames.txt
cmp /tmp/emis_frames.txt reference/fixtures/fortran/emis_frames.txt
```

### Emission-model dispatch

The native reference runs the 22 names recognized by the active emissivity module. Each uses three fluid samples and three successive frequency sets. It seeds the transfer buffer and applies alternating, empty and full coefficient masks without clearing it between calls. For polarized models the dispatcher overwrites the emitted Stokes vector and only the selected transfer columns. For scalar models it writes the intensity and absorption on each call. The Rust standalone `calc_emissivity` entry point accepts both the mask and the per-call MAXJUTT or MAXCOMP arguments through `EmisParams`. The camera and the standalone routine share the same coefficient calculation. The test also checks the native zero pitch-angle initialization for BBPOL.

Twenty names use the native generic dispatcher. The original has no generic branch for `lambda` or `FBB`, so their references use the original dedicated routines. For `INTERP` and `INTERPPOL` only the emitted intensity is defined in the native work array. The comparison excludes the other columns. The separate `polsynchemis_wrapper` path covers each of its six synchrotron model names. The `lambda` helper fills the complete scalar or polarized emission array with ones and clears its transfer array regardless of the selected model.

Across the three paths, 1,680 defined coefficients were compared on x86-64 Linux. Every expected zero matched. The largest nonzero relative difference was 1.90×10⁻¹⁵. The regression allows 5×10⁻⁷ for nonzero coefficients, including models that use single-precision tabulations. This check covers emission from prescribed plasma parameters. Simulation-file ingestion and conversion to those parameters have their own tests. [Native driver](../reference/upstream/emis_dispatch.f90) · [Rust comparison](../crates/grtrans-physics/tests/emis_dispatch.rs)

Build the [upstream archive](#emission-frame-and-optical-depth), then run the following from the Rust checkout. The executable reads the original Chandrasekhar table and writes `emis_dispatch.txt` in its working directory.

```sh
gfortran -fopenmp -I"$upstream" reference/upstream/emis_dispatch.f90 "$upstream/libgrtrans.a" -o /tmp/grtrans-emis-dispatch
work=$(mktemp -d)
cp "$upstream/ch24_vals.txt" "$work/"
(cd "$work" && /tmp/grtrans-emis-dispatch)
cmp "$work/emis_dispatch.txt" reference/fixtures/fortran/emis_dispatch.txt
```

### Geokerr inverse radius and angular integrals

GEOR takes the final polar angle and solves for the inverse radius. On x86-64 Linux, 38 ray configurations yielded 140 comparisons of all 18 reported fields including the roots, turning flag and intermediate integrals. The largest absolute difference divided by max(1, |reference|) was 5.03×10⁻¹⁵. Tests cover radial classes 1, 2, 3, 5, 6, 7 and 8, class 0 rejections, both initial radial directions, repeated roots, equator-crossing and single-hemisphere orbits, and timing enabled and disabled. The degenerate equatorial input exits before reaching the native class 4 branch. [GEOR driver](../reference/upstream/geokerr_inverse.f90) · [Regression](../crates/grtrans-geodesics/tests/inverse_radius.rs)

When the supplied starting radius lies between forbidden radial roots, the native routine moves it to the boundary chosen by the initial direction. Rust now reports the corrected coordinate and uses it on subsequent ray steps. It also retains completed angular terms on rejection and passes the real parameter H1 from the complex-root inversion to the timing routine. Five complete inverse-radius trajectories (twenty samples in total) check all seven sample fields. A sixth, radius-sampled trajectory checks that the corrected starting point leads to an empty result for the selected interval. The largest scaled sample difference was 9.51×10⁻¹⁴. The direct and trajectory regression limits are 3×10⁻¹⁰. The direct GEOR harness explicitly initializes the caller's work variables. In several exact-root paths the original leaves a work value untouched, so their direct comparisons use that supplied value.

The standalone polar time and azimuth routines now take reusable integral state. The reference covers complete and incomplete Legendre integrals, phases on both sides of π/2, symmetric and asymmetric polar roots, both hemispheres, and the pole-crossing special case. On repeated calls the saved initial and complete terms are preserved or updated as in the native routine. The 300 Legendre calls and 40 angular-motion calls agreed exactly on all 2,720 output fields. The test supplies a zero initial RJ cache for the pole case and allows a scaled difference of 3×10⁻¹³. [Angular driver](../reference/upstream/geokerr_angular.f90) · [Regression](../crates/grtrans-geodesics/tests/angular_integrals.rs)

The bounds-checked original and an optimized build with uninitialized real variables initialized to signaling NaN gave identical records for both fixtures. From the Rust checkout, set `upstream` to c76cb11 and run:

```sh
gfortran -O0 -fcheck=bounds -std=legacy -ffixed-line-length-132 "$upstream/geokerr_wrapper.f" reference/upstream/geokerr_angular.f90 -o /tmp/grtrans-angular
/tmp/grtrans-angular > /tmp/geokerr_angular.txt
cmp /tmp/geokerr_angular.txt reference/fixtures/fortran/geokerr_angular.txt
gfortran -O0 -fcheck=bounds -std=legacy -ffixed-line-length-132 "$upstream/geokerr_wrapper.f" reference/upstream/geokerr_inverse.f90 -o /tmp/grtrans-inverse
/tmp/grtrans-inverse > /tmp/geokerr_inverse.log
grep -E '^(ray|sample|history|radial|point) ' /tmp/geokerr_inverse.log > /tmp/geokerr_inverse.txt
cmp /tmp/geokerr_inverse.txt reference/fixtures/fortran/geokerr_inverse.txt
```

### Pixel-to-geodesic interface

The native driver allocates a camera, initializes its pixels, runs the time pass on single-sample cameras, constructs each geodesic and releases the per-ray and camera storage. The Rust test repeats the same lifecycle with owned arrays. The six configurations cover both camera modes, rectangular and circular grids, and rays with one or twelve requested samples. The Rust camera runner and the standalone timing interface share the same parallel implementation. The selected pixels retain their arrival times and the timing pass disables extra samples around radial turns.

A single-sample radial ray can start on the returning side of the turn. Rust previously skipped that sample and left zeros in its output. It now follows the returning branch even with zero preceding samples and no requested turn refinement. The ray structure also exposes the per-ray observer azimuth in radians, using the original single-precision value of π to convert the camera input.

The regression compares 9,738 fields from 36 rays and 300 samples, including each sampled position, wave vector, both covariant metrics, affine parameter and both turn markers. With the optimized x86-64 Linux reference the largest difference divided by max(1, |reference|) was 7.28×10⁻¹². The test limit is 3×10⁻⁸. Recompiling the native geodesic routines with bounds checking and uninitialized reals initialized to signaling NaN kept all results finite. The largest scaled difference between the two native builds was 3.96×10⁻¹⁵.

Two additional file-backed rays check the defined data from the original optional-file-unit entry point. They cover successful and negative-radius status, fractional turn markers, sky coordinates from the file header, and reading consecutive records. The original file loader leaves wave vectors and metrics unassigned. The Rust `TabulatedRay` type exposes its recorded quantities and the original radius-sum status. [Native driver](../reference/upstream/geodesic_camera.f90) · [Rust comparison](../crates/grtrans/tests/geodesic_camera.rs)

To regenerate, build the [upstream archive](#emission-frame-and-optical-depth) and run the following from the Rust checkout:

```sh
gfortran -fopenmp -I"$upstream" reference/upstream/geodesic_camera.f90 "$upstream/libgrtrans.a" -o /tmp/grtrans-geodesic-camera
work=$(mktemp -d)
(cd "$work" && /tmp/grtrans-geodesic-camera)
cmp "$work/geodesic_camera.txt" reference/fixtures/fortran/geodesic_camera.txt
```

## Per-ray transfer and source conversion

The original `grtrans_driver` was called directly on three nonadjacent pixels of a 4×4 POWERLAW camera with two source cutoffs and two frequencies. The native driver wrote into the second camera group, leaving sentinel values in all unselected pixels and camera groups. For the corresponding sparse Rust images, the two screen coordinates, all four Stokes values and all 19 volume diagnostics matched exactly after single-precision camera storage on Linux. The regression allows relative error below 10⁻⁴ for each nonzero channel and requires exact zeros. Separate surface and camera-storage comparisons cover single-point diagnostics and empty pixels.

The transfer-state fixture exercises 80 allocation and release cycles, including all four solver modes, scalar and polarized intensities, with and without diagnostics, and zero through four samples. The Rust state retains the original sample count separately from the integrated count. Its diagnostic buffer has seven entries on surface rays and nineteen for a volume.

Six source conversions compare both the converted fluid and the values assigned to its emissivity. They cover constant and thermal-tail sources on POWERLAW and SARIAF, FFJET scaling and PHATDISK spectra. The source cutoff, temperature ratio, jet fraction and model-specific inputs were checked at four samples. The largest relative difference in the assigned nonzero values was 1.95×10⁻¹⁶ on Linux. The spectral grid and point-major flux table matched exactly. Simulation-file conversions have separate coverage in the fluid inventory.

To regenerate, build the upstream archive, set `upstream` to its absolute source directory and run from the Rust repository root.

```bash
work=$(mktemp -d)
cp reference/upstream/powerlaw_heating.in "$work/inputs.in"
for routine in per_ray_driver fluid_emission_conversion rad_trans_state; do
  gfortran -fcheck=all -fopenmp -I"$upstream" "reference/upstream/$routine.f90" "$upstream/libgrtrans.a" -lcfitsio -o "$work/$routine"
done
(cd "$work" && ./per_ray_driver && ./fluid_emission_conversion && ./rad_trans_state >rad_trans_state.txt)
cargo test --release -p grtrans --test per_ray_driver --test fluid_emission_conversion --test rad_trans_state
```

## Hessenberg factors and Krylov orthogonalization

The Rust `odepack::hessenberg` module exposes the adjacent-pivot LU factorization and solve (DHEFA and DHESL), rectangular QR factorization and least-squares solve (DHEQR and DHELS), and modified Gram–Schmidt with a finite basis window (DORTHOG). The SPIOM and GMRES integrators use the same column updates and orthogonalization. The standalone matrix interfaces use column-major buffers and one-based LU pivots. A QR solve retains the final transformed right-hand-side component. Rust reports singular solves before modifying the right-hand side.

The native fixture exercises orders one through six in five matrix families, with row interchanges, equal-magnitude pivot choices, triangular matrices and singular diagonals. It compares full and incrementally enlarged factors. Across 120 factorizations, 92 nonsingular solves and the retained right-hand sides for singular cases, all 2,930 numerical entries matched exactly on Linux. The test also checks pivots, native status values and unchanged padding. The tolerance is 2×10⁻¹³ times max(1, |reference|). For incremental factorization the native status refers to the new step. An earlier zero diagonal can still make a solve singular.

A second fixture covers 40 orthogonalizations, including windows zero through four, exact zero vectors, tiny and large magnitudes, and two cases where a second projection changes the vector. It checks the residual vector, its norm and the updated coefficient column. It allows relative error of 3×10⁻¹³ plus eight units of the smallest positive subnormal.

To regenerate from the built Fortran archive's `odepack_aux.o`, set `upstream` to its absolute source directory and run from the Rust checkout.

```bash
work=$(mktemp -d)
for routine in hessenberg krylov_orthogonalize; do
  gfortran -fopenmp -fcheck=all "reference/upstream/$routine.f90" "$upstream/odepack_aux.o" -o "$work/$routine"
  "$work/$routine" > "$work/$routine.txt"
done
cargo test --release -p grtrans-transfer --test hessenberg
```

## Analytic fluid sampling and lifecycle

A native driver loads THINDISK, POWERLAW, SARIAF, TOY and SPHACC for three black-hole spins (−0.375, 0 and 0.65625). At six locations it compares the native array dispatcher directly with each model routine. The Rust test repeats both call paths. The comparison includes densities, temperatures, magnetic magnitudes, velocity and magnetic four-vectors, and their metrics wherever the original assigns them. TOY leaves part of its magnetic four-vector undefined, so that vector is excluded. SPHACC leaves the incoming metrics unchanged, which the test checks with preloaded values. The native scalar overload leaves its input untouched. A one-element slice selects the sampling array overload in Rust.

The original POWERLAW and TOY cleanup routines are empty. The reference calls them before resampling. SPHACC releases four lookup arrays on unload and repopulates them when reloaded. Its Rust implementation shares immutable copies of those tables. Native per-ray array allocation and release are checked on all five models.

SPHACC divides by the double-precision radius before storing its reciprocal in single precision. It also squares the field magnitude in single precision and uses a single-precision division in the radial magnetic component. Correcting these operations took the maximum scaled difference for SPHACC from 2.48×10⁻⁷ to zero on Linux. The maximum for THINDISK was 5.95×10⁻⁷, POWERLAW 4.45×10⁻¹⁶, SARIAF 1.37×10⁻⁷ and TOY 4.45×10⁻¹⁶. The regression bound for the sampled fields is 2×10⁻⁶ times max(1, |reference|).

With `upstream` set to the built source directory, run from the Rust checkout:

```bash
work=$(mktemp -d)
gfortran -fcheck=all -fopenmp -I"$upstream" reference/upstream/analytic_fluid_dispatch.f90 "$upstream/libgrtrans.a" -lcfitsio -o "$work/sampling"
(cd "$work" && ./sampling)
cargo test --release -p grtrans-physics --test analytic_fluid_dispatch
```

## Camera fluid arguments and filename widths

The GRTRANS namelist stores four strings of 250 bytes. The camera passes the first 100 bytes of each to `assign_fluid_args`. The regression checks all four strings after Fortran blank padding, all eleven signed integers and all 28 double-precision parameters. Every field matches the original assignment on Linux. It uses distinct parameter values, a filename longer than 100 bytes and the two endpoints of the 32-bit integer range. The Rust loader reports an out-of-range integer before opening a snapshot. [Input deck](../reference/upstream/fluid_arguments.in) · [Native driver](../reference/upstream/fluid_arguments.f90) · [Native values](../reference/fixtures/fortran/fluid_arguments.txt) · [Rust regression](../crates/grtrans/tests/fluid_arguments.rs)

The CLI and legacy Python `pgrtrans.grtrans_main` honor the narrower model declarations. NUMDISK and FFJET take 40 bytes of the dump name. HARM takes 40 each for the dump and header. MB09 takes 20 bytes of the simulation name and THICKDISK takes 40. Filenames in the Fortran comparisons use ASCII. For UTF-8 strings, Rust keeps complete characters within the byte limit. The Rust library and Python `run_image` accept full-length paths.

To repeat the camera comparison, copy the distributed NUMDISK temperature table to a name of 40 ASCII characters. Set `fdfile` to that name followed by an extra suffix, use the distributed NUMDISK input deck with `cflag=0`, and run each executable from the directory containing the table and `ch24_vals.txt`. On Linux all 42 sequential records matched byte for byte across the six images, including 864 Stokes values. [NUMDISK case](../reference/fixtures/numdisk/) · [Python interface regression](../tests/python/test_pgrtrans_api.py)

To regenerate the argument fixture with a built GRTRANS c76cb11 checkout, set `repo` and `upstream` to absolute checkout paths and run in an empty directory.

```sh
cp "$repo/reference/upstream/fluid_arguments.in" .
gfortran -fcheck=all -fopenmp -I"$upstream" "$repo/reference/upstream/fluid_arguments.f90" \
  "$upstream/libgrtrans.a" -lcfitsio -o args
./args
cmp fluid_arguments.txt "$repo/reference/fixtures/fortran/fluid_arguments.txt"
```

## Disk and jet fluid samplers

The native driver compares the array dispatcher to the standalone NUMDISK, PHATDISK and FFJET samplers at six off-axis points and three spins (−0.375, 0 and 0.65625). The two native entry points returned identical fields. The Rust comparison uses each model’s dispatch path and checks the two four-vectors and their ten stored metric components. NUMDISK adds disk temperature, PHATDISK adds the flux at five frequencies, and FFJET adds density, pressure and magnetic magnitude. The distributed NUMDISK table and the generated five-by-five FFJET grid are checked-in inputs. The jet file has no pressure column. This reference sets its in-memory pressure array to zero, as in the Rust reader. [Native program](../reference/upstream/tabulated_fluid_samples.f90) · [Input grids](../reference/fixtures/) · [Native samples](../reference/fixtures/fortran/tabulated_fluid_samples.txt) · [Rust regression](../crates/grtrans-physics/tests/tabulated_fluid_samples.rs)

| Largest difference on x86-64 Linux | NUMDISK | PHATDISK | FFJET |
| --- | ---: | ---: | ---: |
| Temperature or plasma primitives | 0 | — | 1.79×10⁻⁷ |
| Four-vector components | 1.73×10⁻⁸ | 1.60×10⁻⁸ | 8.95×10⁻⁸ |
| Metric components | 1.37×10⁻⁷ | 1.37×10⁻⁷ | 1.37×10⁻⁷ |
| Tabulated flux | — | 1.50×10⁻⁶ | — |

The flux error is scaled by the larger of the native magnitude and 10⁻³⁵. All other errors are scaled by the larger of the native magnitude and one. The radius and angle passed to the velocity metric are single precision. The polarization vector carries its own double-precision metric. Keeping that metric reduced the maximum PHATDISK polarization metric error below 4.38×10⁻¹⁶. The original PHATDISK optional-argument camera initializer passes an undefined filename to the thin-disk reader and omits grid allocation. The reference uses an explicit file with the same thin-disk and PHATDISK parameters, then calls the original sampler.

To reproduce, set `repo` and `upstream` to absolute paths to this repository and a built GRTRANS c76cb11. From a writable directory run the following on little-endian Linux.

```sh
cp "$repo/reference/fixtures/numdisk/phatdiskm8st25.bin" disk.bin
cp "$repo/reference/fixtures/fortran/ffjet_little.dat" jet.dat
gfortran -fcheck=all -fopenmp -I"$upstream" "$repo/reference/upstream/tabulated_fluid_samples.f90" \
  "$upstream/libgrtrans.a" -lcfitsio -o samples
./samples
(cd "$repo" && cargo test --release -p grtrans-physics --test tabulated_fluid_samples -- --nocapture)
```

## Incremental GRTRANS LSODA wrapper

`LsodaWrapper<N>::new` stores the start time and tolerances without reading the state or calling the derivative. Pass the active equations to `advance`. The wrapper stores the requested time even when one internal step returns a state at a different time, and releases its solver history on drop. GRTRANS uses the same interface to integrate a whole output grid.

The native driver initializes and destroys the module 12 times. Its 53 calls cover all five output tasks, four Jacobian modes, repeated initial times, backwards integration, the original unset task and a one-step work limit. All state values, saved times, status messages and defined counters matched on Linux. The shortened equation-count cases leave a third caller-owned value untouched. To regenerate, link the driver with the pinned `odepack.o` and `odepack_aux.o` using OpenMP and run it in a writable directory. [Fortran driver](../reference/upstream/lsoda_wrapper.f90) · [Rust comparison](../crates/grtrans-transfer/tests/lsoda_wrapper.rs)

## GRTRANS LSODA time-grid wrapper

The public Rust `odepack::lsoda_basic` integrates a system at a sequence of requested times using scalar tolerances. The camera uses the same function. It returns every sample, the final or last accepted state, the native status, and four counters in the original order (right-hand-side calls, Jacobian evaluations, last method and accepted steps). The companion `lsoda_message` supplies the nine defined GRTRANS status descriptions. The separate `Lsoda` session interface supports individual solver calls. [Rust implementation](../crates/grtrans-transfer/src/odepack/grid.rs) · [Native driver](../reference/upstream/lsoda_time_grid.f90) · [Regression](../crates/grtrans-transfer/tests/lsoda_time_grid.rs)

Sixteen two-equation grids cover forward and backward integration, repeated times, a switch to BDF, step bounds, excessive work, a convergence failure and an invalid request after a successful step. All 224 sampled and returned state components, all sixteen statuses and all 48 defined counters matched on x86-64 Linux. On failure the wrapper clears the full sample history. The separately returned state can still contain an accepted solution. Where the original leaves counters undefined on entry failure or an all-equal grid, Rust returns zero.

The presence of the native `mt` argument selects a stopping point at the *maximum* of the requested times. A descending grid with that option can be rejected at its first step. Without `mt`, a backward integration is supported. The native wrapper enables optional step inputs only when `mxs` is supplied. With that argument omitted, GRTRANS ignores the supplied minimum and maximum steps. [Reference values](../reference/fixtures/fortran/lsoda_time_grid.txt)

To regenerate using the original executable code, set `repo` and `upstream` to absolute paths and run from an empty directory.

```sh
gfortran -fcheck=all -fopenmp -I"$upstream" "$repo/reference/upstream/lsoda_time_grid.f90" \
  "$upstream/libgrtrans.a" -o grid
./grid
cmp lsoda_time_grid.txt "$repo/reference/fixtures/fortran/lsoda_time_grid.txt"
```

## ODEPACK message controls and roundoff

GRTRANS disables the writes inside ODEPACK’s XERRWD. In ten subprocess runs spanning five severity levels and both print settings, the native diagnostic output file stayed empty. Only level 2 executed a Fortran STOP. The Rust interface returns `ControlFlow::Break(())` for that severity, allowing the calling program to decide whether to terminate. Controls belong to the caller. The IXSAV interface returns the old stored value before applying a replacement. Tests cover 36 reads and writes through the raw and validated setters, including reset of the logical unit to its default of 6. [Native driver and subprocess probes](../reference/upstream/odepack_controls.f90) · [Rust controls](../crates/grtrans-transfer/src/odepack/controls.rs)

The native DUMACH result was 2⁻⁵² for binary64 under round-to-nearest. All 18 DUMSUM additions agreed bit for bit, including rounded ties, cancellation, negative zero, subnormals and overflow to infinity. The Rust stepper uses the compile-time result of the native halving algorithm. [Reference values](../reference/fixtures/fortran/odepack_controls.txt) · [Rust regression](../crates/grtrans-transfer/tests/odepack_controls.rs)

To reproduce in an empty directory with a built GRTRANS c76cb11 checkout, compile the program under the name `controls` so it can launch the fatal cases separately.

```sh
gfortran -fcheck=all "$repo/reference/upstream/odepack_controls.f90" \
  "$upstream/libgrtrans.a" -fopenmp -o controls
./controls
cmp odepack_controls.txt "$repo/reference/fixtures/fortran/odepack_controls.txt"
```

## Advancing a loaded fluid model

Rust callers can advance the observer time of a loaded model with `LoadedFluid::advance(dt)`. This is the same operation the camera uses between frames. An analytic hotspot receives the single-precision timestep of its original routine. Snapshot series receive a double-precision timestep and retain the precision of each model’s stored time offset. A failed HARMPI reload leaves the previous window available for a retry. For HARM and HARM3D with one resident dump, select the series loader when planning to advance it. The standalone single-snapshot loader holds a fixed snapshot. [Library method](../crates/grtrans-physics/src/fluid.rs) · [Camera loop](../crates/grtrans/src/run.rs)

On Linux the original dispatch routine and direct calls to the individual model routines produced byte-identical output in two Fortran drivers. Together they cover three spins and both hotspot clocks, plus compact HARMPI sequences with and without electron heating. The Rust public interface matched all 6,336 hotspot samples and all 2,208 HARMPI fields in the existing bounds-checked references, including partial steps, ordinary advances and a full reload. The HARMPI comparison uses the documented correction to the original snapshot shift. [Orbiting hotspots](#orbiting-hotspot-fluid-samples) · [Native HARMPI driver](../reference/upstream/harmpi_window.f90) · [HARMPI correction](../reference/upstream/harmpi-series.patch)

To compare the native entry points, link each driver to the full upstream library. For HARMPI, put the corrected HARMPI object before the static library. Each driver accepts `dispatch` to use `advance_fluid_timestep`. In an empty working directory run each executable once without arguments and once with `dispatch`, saving the first result before the second run. Compare `hotspot_fluid.txt` or `window.txt` with the first result. [Native hotspot driver](../reference/upstream/hotspot_fluid.f90) · [Hotspot regression](../crates/grtrans-physics/tests/hotspot_fluid.rs) · [HARMPI regression](../crates/grtrans-physics/tests/harmpi_window.rs)
