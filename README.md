# grtrans-rs

A Rust port of **GRTRANS**, the general-relativistic, polarized radiative
transfer code by [Jason Dexter](https://github.com/jadexter/grtrans)
([Dexter 2016](https://ui.adsabs.harvard.edu/abs/2016MNRAS.462..115D),
[Dexter & Agol 2009](https://ui.adsabs.harvard.edu/abs/2009ApJ...696.1616D)).

## Fortran feature parity

**Full feature parity is still in progress.** The reference is Jason Dexter’s GRTRANS at `c76cb11`. Use the tables below to check whether your model, input format and solver have been compared with Fortran. Rows identify the data used and the agreement measured. [Upstream revision](https://github.com/jadexter/grtrans/tree/c76cb11) · [Detailed porting matrix](docs/PORTING_MATRIX.md)

For a first comparison, the student lab reproduces a THINDISK image and changes the camera inclination. For a research input, start with its model row and check the snapshot format, physical quantities and validation data. [Thin-disk lab](docs/THINDISK_LAB.md)

[Source coverage](#source-coverage) · [Geometry and cameras](#geometry-rays-and-cameras) · [Fluid models and snapshots](#fluid-models-and-snapshots) · [Emission and transfer](#emission-and-transfer) · [I/O and Python](#input-output-and-python-interfaces) · [Standalone ODEPACK drivers](#standalone-odepack-drivers) · [Camera errors](#validation) · [Remaining work](#remaining-parity-work)

### Source coverage

<!-- fortran-inventory:start -->
The source audit covers 727 definitions in 59 Fortran files. 604 have individual reference checks linked in the inventory. 1 has no defined upstream result. 122 still need individual checks.

| Source area | Definitions | Individually checked | Upstream result undefined | Still to check |
| --- | ---: | ---: | ---: | ---: |
| Core infrastructure | 142 | 142 | 0 | 0 |
| Geodesics | 52 | 52 | 0 | 0 |
| Emissivity | 83 | 66 | 0 | 17 |
| Radiative transfer | 133 | 84 | 0 | 49 |
| Fluid models | 266 | 209 | 1 | 56 |
| Driver, IO, program | 47 | 47 | 0 | 0 |
| Fortran tests | 4 | 4 | 0 | 0 |
<!-- fortran-inventory:end -->

The undefined result is the unused scalar overload of IHARM’s `findx2iharm`. The original function never assigns its return value. The array overload and both coordinate mappings used for IHARM images have reference tests. [IHARM coordinate comparisons](docs/PORTING_MATRIX.md#iharm-coordinate-transforms)

A camera test exercises several routines together. The count above tracks individual comparisons. Use the feature tables for the models, file formats and observables tested on each workflow. [Procedure inventory](docs/SOURCE_INVENTORY.md#fortran-procedure-inventory) · [Validation cases and tolerances](docs/VALIDATION_PLAN.md)

### Geometry, rays and cameras

| Feature | Rust status | Evidence or remaining work |
| --- | --- | --- |
| Physical constants | All 12 values compared bit for bit | Rust preserves the original cgs values, including the rounded solar mass, as well as π and the squared speed of light. [Fortran reference](reference/upstream/physical_constants.f90) · [Binary64 values](reference/fixtures/fortran/physical_constants.txt) |
| Integration and root finding | All five math routines compared with Fortran | Row dot products, cumulative sums, trapezoids, and scalar and batched Brent iteration histories matched on 754 values. [Reference cases](docs/PORTING_MATRIX.md#integration-and-root-finding) |
| Interpolation and polynomial derivatives | Tested in both grid precisions and the native single-precision polynomial interface | Compares bracketing, 2D–4D interpolation, Newton coefficients and derivatives through order nine. All 1,289 numeric comparisons matched on Linux. [Cases and precision](docs/PORTING_MATRIX.md#interpolation-and-polynomial-evaluation) |
| Four-vector algebra | All 72 original routines exercised | Scalar and array comparisons cover the two precisions, metric assignment, normalization cutoffs, component arithmetic and equality. [Precision and metric conventions](docs/PORTING_MATRIX.md#four-vector-overloads) |
| Geokerr solver | All 30 routines have individual checks | Inverting polar angle to obtain radius was compared on 140 calls, including radial turns, rejected rays and complex roots. The tests also follow the travel time, azimuth and affine parameter of complete rays. [Measured differences and input limits](docs/PORTING_MATRIX.md#geokerr-inverse-radius-and-angular-integrals) |
| Geokerr camera initialization | Standard circular and rectangular grids compared directly | All 11,648 defined outputs from 224 configurations matched the original. A further 56 circular cameras required a radial work-array dimension correction in the Fortran reference. Two equatorial observer rays also matched at every sample. [Cases, precision and upstream limitation](docs/PORTING_MATRIX.md#geokerr-camera-initialization) |
| Geokerr polar motion | Nine routines compared directly | Checked the polar turning points, sampling through multiple turns, four polar integrals, Jacobi functions, inverse hyperbolic secant, and quadrature nodes and weights. On Linux all 3,013 finite outputs matched Fortran, including rays initialized at a turning point. The out-of-domain secant produced NaN in both codes. [Inputs and limits](docs/PORTING_MATRIX.md#geokerr-polar-motion) |
| Kerr geometry and polarization | All 35 routines have individual checks | Four native Fortran cases exercise metric precision, orbits, redshift, polarization transport and both comoving-frame conventions. Separate tests cover the three angular integrals. [Cases and measured errors](docs/PORTING_MATRIX.md#kerr-geometry-and-polarization) |
| Kerr geodesics and camera | All 11 high-level routines have individual checks | Six camera configurations compare four-positions, wave vectors, metrics, turning flags and arrival times at 300 samples. Single-sample rays on the return leg now report their physical radius and time. File-backed rays retain fractional turning markers. [Camera tests](docs/PORTING_MATRIX.md#pixel-to-geodesic-interface) · [Ray-file contents](docs/PORTING_MATRIX.md#standalone-geodesic-records) |
| Repeated radial roots and pole crossings | Time and azimuth tested at and near the critical radius | Both radial functions matched on 1,440 finite values, with the same infinities and NaNs at the repeated root. Two Schwarzschild rays also matched in the azimuth they report after crossing a pole. [Cases and singular limits](docs/PORTING_MATRIX.md#repeated-radial-roots-and-schwarzschild-pole-crossings) |
| Kerr polynomial roots | Root estimates and iteration counts tested | Ten comparisons include complex coefficients, a repeated root, zero-derivative starting points and coefficients scaled by 10¹⁸⁰ or 10⁻¹⁸⁰. All iteration counts matched Fortran. [Inputs and numerical results](docs/PORTING_MATRIX.md#laguerre-polynomial-roots) |
| Radial integrals and Kerr ray timing | Five integral routines and a four-real-root ray tested | All 30 integral values matched Fortran on Linux. Five points on an ingoing ray cover a short step and a polar turning point. The largest absolute difference in the time, azimuth, affine parameter or polar-motion outputs was 5.7×10⁻¹⁴. [Reference inputs and tested limits](docs/PORTING_MATRIX.md#kerr-radial-integrals-and-ray-timing) |
| Optional ray diagnostics (`extra=1`) | Tested on two cameras | Seven polarization and angle channels for single-point rays and nineteen optical-depth and weighted plasma quantities for integrated rays. The THINDISK and SARIAF comparisons cover every channel. [Channel order and undefined averages](docs/PORTING_MATRIX.md#ray-diagnostic-channels) |
| Geodesic debug dump (`debug=1`) | Tested on individual rays | Writes `geodebug.out` for the last selected pixel and frequency. The upstream Python reader opens it. Fortran comparisons cover geodesics, plasma, transfer coefficients, Stokes histories, and frame vectors. [Selection, layout and numerical limits](docs/PORTING_MATRIX.md#geodesic-debug-dump) |

### Fluid models and snapshots

| Feature | Rust status | Evidence or remaining work |
| --- | --- | --- |
| FFJET snapshot reader and local plasma | Both byte orders, including split sequential records | The reader preserves both auxiliary arrays. At 36 locations across three spins, all 1,116 comparisons of plasma quantities, four-vectors and their metrics matched the bounds-checked Fortran build on Linux. On the distributed jet dump the four-Stokes image error was 3.70×10⁻⁵. [File layout, pressure convention and test domain](docs/PORTING_MATRIX.md#ffjet-snapshot-and-local-plasma) |
| Local plasma conversion and POWERLAW heating | Nine model converters compared | All 1,008 defined density, nonthermal density, magnetic field and temperature values matched Fortran on Linux. A 4×4 POWERLAW camera with `gmin=8` matched Stokes I and Q exactly on Linux. Across twelve combinations of `gmin` and `fbeta`, the largest relative error in any Stokes component was 2.46×10⁻⁴. [Inputs and original heating convention](docs/PORTING_MATRIX.md#local-plasma-conversion-and-powerlaw-heating) |
| PHATDISK and its thin-disk temperature profile | Three spins compared against the original | All 232 flux-table entries and 432 interpolated fluxes matched the bounds-checked Linux Fortran build, including the high-frequency tail. The reference includes the radial and frequency grids, temperatures and angular velocities. [Inputs, tolerances and camera checks](docs/PORTING_MATRIX.md#phatdisk-local-flux-tables) |
| Analytic and bundled models | Tested for specific configurations | THINDISK, FFJET, SPHACC, POWERLAW, SARIAF, PHATDISK, HOTSPOT, SCHNITTMAN and TOY have fixtures. Some upstream calculations require documented choices for undefined values. |
| Fluid samples for THINDISK, POWERLAW, SARIAF, TOY and SPHACC | Compared at six locations and three black hole spins | The array dispatcher and each standalone sampler reproduced the defined density, temperature, velocity and magnetic field values within a scaled difference of 5.95×10⁻⁷ on Linux. All sampled SPHACC fields matched exactly. Upstream leaves the TOY magnetic four-vector undefined. [Sampled fields, error measure and exclusions](docs/PORTING_MATRIX.md#analytic-fluid-sampling-and-lifecycle) |
| Orbiting hotspots | Local plasma and spot-frame coordinates tested | The Schnittman model reproduces the single-precision Gaussian cutoff and orbital phase. The Broderick–Loeb model returns the local Kerr metric with its spot-frame coordinates. All 6,336 sampled values matched bounds-checked Fortran on Linux. [Spin, time and cutoff cases](docs/PORTING_MATRIX.md#orbiting-hotspot-fluid-samples) |
| Local POWERLAW, SARIAF, SPHACC and TOY profiles | Compared before ray integration | All 4,752 profile values matched the bounds-checked Fortran build on x86-64 Linux, including the SARIAF polar NaNs. SPHACC covers both table endpoints within the common radial domain. [Parameters, tables and domain](docs/PORTING_MATRIX.md#standalone-analytic-plasma-profiles) |
| NUMDISK temperature tables | Tested on the distributed 136×136 table and a generated table | The standalone reader exposes scaled radii, azimuths and temperatures. All 192 values matched Fortran across twelve files with ordinary, padded or split records in both byte orders. All 72 sampled temperatures and angular velocities also matched on Linux at three black hole spins. [Table readback and sampling](docs/PORTING_MATRIX.md#standalone-numdisk-tables) On the original `phatdiskm8st25.bin` table all 864 Stokes samples matched the Fortran FITS output on Linux at two inclinations and three frequencies. [Data and reproduction](docs/PORTING_MATRIX.md#numdisk-distributed-temperature-table) |
| HARM simulation snapshots | Tested on the shipped dump and generated sequences | The 2D formatted reader handles single dumps and sequences on a common grid. On generated sequences with varying density, internal energy and field strength, the largest relative difference in summed flux was 3.0×10⁻⁸ for density emission and 1.19×10⁻⁵ across the thermal Stokes components. With changing four-velocities, the largest normalized per-Stokes pixel error was 4.92×10⁻⁵ using the [corrected Fortran velocity history](docs/PORTING_MATRIX.md#harm-moving-velocity-reference). The shipped 150×150 intensity image differs by 0.0551%, within the upstream 1% tolerance. |
| HARM grid headers and formatted records | Separate grid headers, wrapped records and packed cells tested | Single-dump and time-series cameras enforce the original spin tolerance. Both matched Fortran at the two limits and immediately outside them. On the distributed dump, all 168 stored field values sampled across twelve cells matched a scalar Fortran build. A three-frame run also checks all 192 Stokes values when each dump supplies its own timestamp. [Formats, build differences and comparisons](docs/PORTING_MATRIX.md#harm-snapshot-headers-and-polar-columns) |
| 2D HARM coordinate and vector transforms | Three standalone routines tested | All 495 polar residual, grid-coordinate and vector-component comparisons matched Fortran on Linux across five polar grid slopes. At the rounded south pole the Rust map returns the grid boundary. The original root finder stops there. [Coordinates and pole convention](docs/PORTING_MATRIX.md#standalone-2d-harm-coordinates) |
| HARM-family plasma conversion | Compared directly for HARM, HARM3D, HARMPI and IHARM | Thermal and nonthermal electron densities, field strength and electron temperature were checked on six cells across temperature prescriptions and magnetization cutoffs. All 1,122 finite results in the conversion and cutoff tests matched on Linux, including values at the cutoff. Both codes returned NaN for the same 90 outputs. [Cases and limits](docs/PORTING_MATRIX.md#harm-family-cgs-conversion) |
| HARM3D | Tested on generated snapshots | Reads 35-column binary and formatted camera dumps. On a generated formatted snapshot, density error was 4.9×10⁻⁹ and all four thermal Stokes errors were below 8.6×10⁻⁸. Across three formatted frames the largest per-Stokes error was 1.03×10⁻⁷. [Formatted layout and reference build](docs/PORTING_MATRIX.md#harm3d-formatted-snapshot) Standalone readers also handle the alternative header and separate sequential coordinate file. [Header and grid formats](docs/PORTING_MATRIX.md#harm3d-standalone-grid-and-header) On the binary layout a 4×4 DELO camera with moving plasma agreed with Fortran to 9.7×10⁻⁹ in density emission. Per-Stokes errors were at most 7.2×10⁻⁷ for thermal and 2.6×10⁻⁷ for power-law synchrotron. Three-frame series with changing velocities use timestamps from the dump headers and keep each velocity with its snapshot. Against a Fortran build with those fixes, per-Stokes errors were below 8×10⁻⁷. Production dumps remain unverified. [Reference conventions](docs/PORTING_MATRIX.md#harm3d-time-series) |
| HARM3D standalone snapshot reader | Both binary byte orders and formatted text tested | Exposes the six stored binary grid fields, density, energy and both four-vectors. On generated snapshots all 384 raw binary fields matched Fortran exactly. The largest scaled difference in a transformed vector was 1.17×10⁻⁷. [File layouts and reference results](docs/PORTING_MATRIX.md#standalone-harm3d-snapshot-readback) |
| HARMPI full and small dumps | Tested on generated snapshots | Supports MKS and extended-header BL3 coordinates, four entropy fields, Werner heating and rolling snapshots. The largest measured per-Stokes image error was 2.1×10⁻⁶. The comparison notes identify which runs need fixes to undefined Fortran values. [Layouts and validation](docs/PORTING_MATRIX.md#harmpi-full-and-small-dumps) |
| HARMPI standard MKS coordinates | Tested against the original | Across five grid slopes, all 150 inverse coordinates and all 200 transformed four-vector components matched on Linux. [Standalone transforms](docs/PORTING_MATRIX.md#standard-harmpi-coordinates) |
| HARMPI BL3 coordinates | Tested with two disk/jet geometries | The built-in BL3 geometry matched all 462 sampled values from bounds-checked Fortran on Linux, including transitions near the equator. The standalone map also reproduces all 72 inverse coordinates and all 96 vector components from supplied grid derivatives. The numerical vector comparison uses a correction for an uninitialized Fortran radius. [BL3 transforms and limits](docs/PORTING_MATRIX.md#harmpi-bl3-coordinates) |
| Snapshot timing in HARMPI, IHARM, MB09 and THICKDISK | Tested just before a dump boundary | All four three-frame density cameras switched dumps on the same frame as Fortran. The largest normalized pixel error was 1.06×10⁻⁷. HARMPI also matched all 2,208 sampled fluid and metric values across partial steps, single-dump advances and full reloads. [Cadence, inputs and reference corrections](docs/PORTING_MATRIX.md#snapshot-timing-at-dump-boundaries) |
| Standalone HARMPI snapshot reader | Tested on generated full and compact dumps in both byte orders | Reads coordinates, density, internal energy, entropy fields and both Boyer–Lindquist four-vectors with their metric. Across 5,504 comparisons, the largest scaled difference was 1.87×10⁻⁷ in the metric. Production exports still need independent comparison. [Reader and reference builds](docs/PORTING_MATRIX.md#standalone-harmpi-snapshot-reader) |
| HARMPI headers and metric grids | Tested for both header families and both grid byte orders | Eleven public and extended header variants matched 319 Fortran metadata values. The standalone compact-dump grid reader exposes both metrics and all 16 coordinate derivatives. All 516 values matched on a 12-cell grid in both byte orders. [Headers](docs/PORTING_MATRIX.md#harmpi-simulation-headers) · [Grid format](docs/PORTING_MATRIX.md#harmpi-metric-grids) |
| IHARM flat binary exports | Tested on generated snapshots | Supports MKS and MMKS grids, internal energy and electron entropy. The standalone IHARM reader also exposes formatted header fields, optional radiation units and the regular grid generator. Single-dump polarized images agreed with the original within 7.3×10⁻⁷ per Stokes component. A three-frame entropy run agreed within 9.6×10⁻⁷ using the documented 20-unit cadence. Original simulation dumps remain unverified. [Reader and timing assumptions](docs/PORTING_MATRIX.md#iharm-flat-exports) |
| IHARM coordinate and vector transforms | Both MKS and MMKS tested | Across 60 cases, the largest scaled difference was 5.97×10⁻⁸ in the inverse grid coordinates and 3.55×10⁻¹⁶ in transformed vector components. The reference includes the legacy array residual. The original scalar overload has no defined result. [Inputs, error measure and zero-coordinate behavior](docs/PORTING_MATRIX.md#iharm-coordinate-transforms) |
| IHARM standalone snapshot reader | Both byte orders tested, with and without electron entropy | Returns each cell’s grid position, density, internal energy and Boyer–Lindquist velocity and magnetic four-vectors with their local metric. On generated MKS and MMKS dumps the primitive fields matched Fortran exactly. The largest scaled difference in a vector component was 4.50×10⁻⁷. [Snapshot layouts and comparisons](docs/PORTING_MATRIX.md#standalone-iharm-snapshot-readback) |
| KORAL and KORAL3D polar grids | Both forward and inverse routines compared | Across six header geometries, all forward angles matched. The largest finite inverse-coordinate difference was 1.05×10⁻⁷. Both native modules and Rust identified the same singular inverses. [Coordinate map and limits](docs/PORTING_MATRIX.md#koral-polar-coordinate-transforms) |
| KORAL snapshot headers | 2D and 3D, with and without electron-bin metadata | The library and camera read headers continued across lines, including comma separators and repeated values. Four headers matched every grid and electron-bin field from the original readers. [Header layout and comparison](docs/PORTING_MATRIX.md#koral-snapshot-headers) |
| Standalone KORAL dump arrays | 2D thermal and binned, 3D short thermal, 3D long thermal and binned | Reads coordinates, velocity, magnetic field and thermodynamic values before camera scaling. Five generated dumps matched 1,176 reference values. The comparison documents two upstream indexing corrections. [Formats and original-code limits](docs/PORTING_MATRIX.md#standalone-koral-dump-arrays) |
| KORAL and KORALNTH (2D) | Tested on generated snapshots | Reads formatted grids with stored electron temperatures. At 230 GHz the largest Stokes error across the tested frames was 1.8×10⁻⁶. Binned and thermal-plus-binned intensities agreed within 1.1×10⁻⁷. The time-series and binned references use documented Fortran fixes. Polar rays can give undefined polarized intensities. [Formats, comparison and limits](docs/PORTING_MATRIX.md#axisymmetric-koral) |
| KORAL plasma and nonthermal bins | Six Rust model identifiers checked | For local cells with defined Fortran outputs, all 1,260 comparisons of density, field, temperature and three electron bins matched on Linux. The test covers the disk threshold and both jets. Jet cells whose selection depends on an uninitialized Fortran value use the documented Rust convention. [Conversion cases and limits](docs/PORTING_MATRIX.md#koral-plasma-and-electron-bins) |
| KORAL3D volumes and disk/jet selections | Tested on generated 23- and 38-column volumes | Reads short and long snapshots with periodic azimuths, including cells packed onto one line or continued across lines. On three long-format frames at 230 GHz, both temperature prescriptions agreed with Fortran within 2.63×10⁻⁶ per Stokes component. [Long-format reference](docs/PORTING_MATRIX.md#koral3d-long-format-snapshots) The 4×4 thermal camera, including three frames, agreed with the corrected Fortran reference within 3.3×10⁻⁶ per Stokes component. Disk and jet comparisons use explicit conventions for vacuum cells and magnetization. Production dumps remain unverified. [Formats and reference corrections](docs/PORTING_MATRIX.md#three-dimensional-koral) |
| Standalone KORAL3D electron bins | Tested at 12 points across two generated snapshots | Reads and samples three bins from long-format volumes. The native sampler uses the lower azimuth plane for the bins. Density, temperature, field and velocity were compared on the same rays. [Sampling behavior and measured errors](docs/PORTING_MATRIX.md#standalone-koral3d-electron-sampling) |
| MB09 | Tested on generated snapshots | Single-frame polarized images agreed with Fortran within 1.2×10⁻⁷ per Stokes component. A three-frame sequence and radial jet and wind power profiles also have reference tests. The standalone dump reader also returns density, pressure, coordinate velocities, the magnetic four-vector and uᵗ. All 432 stored values and 40 finite uᵗ values matched Fortran on eight generated exports. [Snapshot readback](docs/PORTING_MATRIX.md#mb09-snapshot-fields) Published simulation dumps remain unverified. [Format, timing and diagnostics](docs/PORTING_MATRIX.md#mb09-snapshots-and-power-profiles) |
| THICKDISK field-line dumps | Tested on generated snapshots | The standalone reader exposes the 30-field header’s grid and physical parameters. All 95 metadata and offset comparisons matched Fortran across five header layouts. Binary and formatted field-line grids and dumps, the sequential grid, the density-floor switch, thermal and power-law transfer, a three-frame sequence, and all 41 shell and jet diagnostics have comparison cases. These use documented fixes to the original small-grid and time-series paths. [Formats, profiles and errors](docs/PORTING_MATRIX.md#thickdisk-field-line-dumps) |
| Standalone THICKDISK field-line reader | Tested in both binary byte orders and formatted slabs | Returns density, pressure and both Boyer–Lindquist vectors with their metric. Rust and Fortran applied the density floor to the same 132 cells. The largest scaled vector difference was 8.10×10⁻⁹. [Field-line readback and native comparison](docs/PORTING_MATRIX.md#standalone-thickdisk-field-line-reader) |
| MB09 and THICKDISK plasma conversion | Standalone and camera behavior tested | Across 144 cells, all 576 physical outputs matched Fortran, including undefined values at zero density. The standalone functions expose those values. Cameras assign zero field and temperature in exterior vacuum. [Outputs and vacuum conventions](docs/PORTING_MATRIX.md#electron-heating-and-snapshot-unit-conversion) |
| THICKDISK full grid dumps | Tested on binary and formatted grids | Reads the timestamp and six coordinates per cell in radial-fastest order. All 2,592 coordinate comparisons matched. Rectangular formatted grids use the documented Fortran array-shape correction. [Formats and padded-header behavior](docs/PORTING_MATRIX.md#standalone-thickdisk-grid-dumps) |
| THICKDISK coordinate transforms | Eleven original routines compared | Covers the stretched radial grid, both polar precisions, inverse coordinates and four-vectors. Across five radial breakpoints, the largest scaled inverse-coordinate error was 6.99×10⁻⁹. The five camera reference cases still passed. [Coordinate conventions and results](docs/PORTING_MATRIX.md#thickdisk-coordinate-transforms) |
| MB09 and THICKDISK coordinate grids | Standalone reader tested for both models | Reads every cell’s coordinates from the original sequential grid file, including singleton axes and nonseparable grids. Across twelve generated files, all 432 coordinate comparisons matched the two Fortran readers exactly. The camera uses separable grids with at least two cells per axis. [Grid formats and camera checks](docs/PORTING_MATRIX.md#mb09-and-thickdisk-coordinate-grids) |
| MB09 coordinate transforms | Fifteen original routines compared | Covers both polar maps, both precisions, stretched radius, inverse coordinates and four-vectors. All 180 inverse-coordinate values matched Fortran on Linux. The largest scaled vector-component difference was 1.88×10⁻¹². [Maps and camera results](docs/PORTING_MATRIX.md#mb09-coordinate-transforms) |
| Time series | Partial | `nt` and `dt` step the analytic hotspots. Tests compare three HOTSPOT and SCHNITTMAN frames with and without the `nload > 1` light-travel-time calculation. Partial cameras use zero for untraced arrival times, which upstream leaves uninitialized. HARM, HARM3D, 2D KORAL, KORAL3D, IHARM, MB09, HARMPI and THICKDISK sequences support travel-time look-back and fractional observer steps. |

### Emission and transfer

| Feature | Rust status | Evidence or remaining work |
| --- | --- | --- |
| Thermal, power-law and binned synchrotron fits | All 14 internal fit and table routines compared | On Linux, both thermal prescriptions reproduced the original Faraday rotation coefficient on either side of its zero for four electron temperatures. The largest relative difference across the 684 individual fit and table samples was 1.85×10⁻¹⁶. [Fit limits, sign changes and reproduction](docs/PORTING_MATRIX.md#synchrotron-fits-and-faraday-rotation) |
| Emission and polarized transfer coefficients | Partial | Blackbody, synchrotron (including the Pandya thermal fit `POLSYNCHSYMTH`), bremsstrahlung, hybrid and tabulated cases have fixtures. RHO density emission and the seven `coefindx` switches are exercised by the [small-camera tests](crates/grtrans/tests/time_and_coefficients.rs). PHATDISK `INTERPPOL` uses the intensity table with four transfer equations and zero for coefficients upstream leaves undefined. KORALNTH supplies the electron spectrum for scalar `BINS` and `HYBRIDTHBINS`. Eight samples compare the binned emission and absorption coefficients to upstream. |
| Modified Bessel functions | All seven upstream routines have comparisons | The K functions reproduce the small positive tail through the last representable values tested. All 100 K outputs and 180 polynomial outputs in the boundary cases matched Fortran on Linux. [Arguments, masks and numerical limits](docs/PORTING_MATRIX.md#modified-bessel-functions) |
| Blackbody and density emissivity | All four standalone routines compared with both original modules | Across 180 samples, all 1,980 emission, absorption and Faraday coefficients matched on Linux, including zero and undefined cases. BBPOL also sets the caller’s color factor to 1.8. [Inputs and comparison](docs/PORTING_MATRIX.md#standalone-blackbody-and-density-coefficients) |
| Polarized disk atmosphere (`BBPOL`) | Original and custom Chandrasekhar tables tested | A camera run reads `ch24_vals.txt` from its working directory when present. Two custom tables gave a maximum scaled Stokes difference of 1.22×10⁻⁷ from Fortran. [Table format and comparison](docs/PORTING_MATRIX.md#polarized-disk-atmosphere-tables) |
| Electron temperature and nonthermal density | Six prescriptions tested against Fortran | Covers CGS and simulation-unit temperature ratios, EHT and entropy-based electron temperatures, Werner heating and the magnetization cutoff for nonthermal electrons. The largest scaled difference was 4.4×10⁻¹⁶. [Inputs, units and limits](docs/PORTING_MATRIX.md#electron-heating-and-snapshot-unit-conversion) |
| Power-law emission parameters | Compared with both Fortran emission modules | The minimum and maximum Lorentz factors and the electron slope retain Fortran’s single-precision parameter rounding. All 126 stored values matched across the scalar and polarized branches, including inputs halfway between adjacent floats. A 4×4 polarized image with a fractional slope agreed with the original executable to 2.91×10⁻⁶ or better in each Stokes component. [Parameter comparison](docs/PORTING_MATRIX.md#power-law-emission-parameters) |
| Electron distribution (`stype`) | Tested with a convention | `const` uses the supplied cutoff. `tail` derives the cutoff and nonthermal density from the local temperature. Two 6×6 polarized SARIAF images at `p2=3` agreed with Fortran within 5.1×10⁻⁸ per Stokes component in normalized absolute error. At `p2=3.5` Rust sets an undefined upstream sine term to zero. |
| Per-ray output and diagnostics | Tested for a polarized POWERLAW volume | Three selected pixels, two electron cutoffs and two frequencies matched the original for I, Q, U, V and all 19 diagnostic channels. Transfer storage was also checked with zero through four ray samples in all four solver modes. [Reference cases and limits](docs/PORTING_MATRIX.md#per-ray-transfer-and-source-conversion) |
| Transfer solvers | Partial | DELO, formal and quadrature paths are implemented. With polarized emissivity, `nvals=1` solves the intensity equation and `nvals=4` solves the coupled Stokes equations. Native Rust LSODA switches between Adams and BDF and is checked against original scalar and polarized histories. The experimental `lsodasph` mode is available. On a 3×3 SARIAF camera the intensity error was below 0.001% for both modes, while relative errors in faint Q or U reached 8.7%. [Solver validation](docs/VALIDATION_PLAN.md#native-lsoda-validation) |
| Emission-model selection and coefficient updates | All 22 named configurations exercised | Checks three frequency and coefficient-mask combinations per model, including reused buffers and per-call Maxwellian decompositions. Across the dispatcher and two standalone helpers, the largest relative difference on 1,680 defined coefficients was 1.90×10⁻¹⁵ on Linux. [Model coverage and exceptions](docs/PORTING_MATRIX.md#emission-model-dispatch) |
| Polarization frame, redshift and optical depth | Scalar and polarized histories compared | Rotation mixes Q and U emission, absorption and Faraday coefficients. Redshift scaling and optical depth were checked across all seven transfer columns, including repeated path coordinates. [Reference values and limits](docs/PORTING_MATRIX.md#emission-frame-and-optical-depth) |
| Historical emissivity and standalone helpers | Tested against both source variants | All 12 historical model names have three-point comparisons. Tests cover the GRay and HEROIC free-free prescriptions, the historical synchrotron wrapper, and tabulated emission with and without absorption. All 59 electron-bin centers and widths matched the original on Linux. [Defined outputs and reproduction](docs/PORTING_MATRIX.md#historical-emissivity-and-standalone-helpers) |
| ODEPACK Krylov linear algebra | Whole matrices and incremental updates tested | The standalone routines factor and solve Hessenberg systems and orthogonalize a new basis vector. All 2,930 numerical entries in the factor and solve comparisons matched the original on Linux, including the residual left after a least-squares solve. [Matrices, tolerances and singular cases](docs/PORTING_MATRIX.md#hessenberg-factors-and-krylov-orthogonalization) |
| ODEPACK error weights and norms | All four tolerance modes and both Jacobian layouts checked | Dense and packed-band Jacobians use the same weighted norm as Fortran. Across 1,135 comparisons, all 1,131 finite results matched on Linux and four RMS values overflowed in both implementations. [Inputs, padding and overflow cases](docs/PORTING_MATRIX.md#odepack-error-weights-and-weighted-norms) |
| ODEPACK coefficients and interpolation | All Adams and BDF orders checked | Rust can read a saved history with padded columns, evaluate a solution or its derivatives in either time direction, and distinguish an invalid derivative order from a time outside the last step. All 2,160 derivative components and 576 coefficient-table entries matched Fortran on Linux. [Reference cases and storage layout](docs/PORTING_MATRIX.md#odepack-method-coefficients-and-dense-output) |
| ODEPACK dense and banded linear systems | Factorization, solve and transposed solve tested | Across 168 matrices, Rust matched every native pivot and singularity report, all 5,499 factor-buffer entries and all 1,536 entries returned by ordinary and transposed solves. [Matrix layouts and tests](docs/PORTING_MATRIX.md#odepack-dense-and-banded-linpack) |
| ODEPACK vector operations | All six bundled level-1 BLAS routines compared | The Rust API supports strided storage, reversed traversal and repeated elements where the original permits them. All 4,144 vector results and all 21 finite norm results matched native Fortran on Linux. [Interfaces, special values and tolerances](docs/PORTING_MATRIX.md#odepack-vector-operations) |
| Standalone ODEPACK | All nine drivers have Fortran comparisons | The [driver list](#standalone-odepack-drivers) identifies the tested configurations. A separate DLSODA/DLSODE comparison covers order caps, minimum step size, changing tolerances and the excessive-accuracy diagnostic. A further 100 forced failures check the weighted error component and evaluation counts for four drivers. |

### Input, output and Python interfaces

| Feature | Rust status | Evidence or remaining work |
| --- | --- | --- |
| Inputs, outputs and Python | Partial | The CLI reads namelists and writes FITS or sequential binary records, including image dimensions and observing frequency. The wheel provides `grtrans_python.run_image`, `geodesic_ray`, and the original `from pgrtrans import pgrtrans` camera interface. The upstream batch driver ran unchanged on a two-frequency, two-inclination SARIAF case with custom Maxwellian weights. Per-Stokes errors were below 3.3×10⁻⁷. The CLI reads all 84 fields in the six main Fortran namelists. A two-frequency comparison covers numeric array sections, character substrings, repeated values and quoted paths. Six POWERLAW images using two, four or six weights for MAXJUTT and MAXCOMP reproduced all 384 single-precision Stokes values on Linux. [Input syntax and limits](docs/PORTING_MATRIX.md#fortran-input-decks) [Python interface and array order](docs/PORTING_MATRIX.md#python-camera-entry-points) |
| Public Kerr ray diagnostic | Reproduces the upstream thin-disk test | Writes the full ray and all five polarization and geometry residuals for pixel 6258. A second case checks 16 samples along a volume ray using a documented correction to the Fortran caller. [Run the diagnostic and interpret the residuals](docs/PORTING_MATRIX.md#public-kerr-ray-diagnostic) |
| Public fluid plane diagnostics | HARM, FFJET and HOTSPOT compared | The example reproduces the 128×128 cylindrical maps, a 20-frame hotspot orbit and the corresponding summary files. The largest peak-scaled field differences were 3.11×10⁻⁶ for HARM and 1.81×10⁻⁶ for FFJET. [Run the diagnostics](docs/PORTING_MATRIX.md#public-fluid-plane-diagnostics) |
| Polarized surface diagnostics | CLI output and both local driver routines compared | The camera saves the emitted Stokes vector before applying the Chandrasekhar polarization law for the diagnostic output. A 3×4 THINDISK run reproduced all 132 saved values on Linux, including its seven diagnostics per pixel. The Python camera and its array cleanup also have an independent native comparison. [Surface camera and driver entry points](docs/PORTING_MATRIX.md#surface-camera-and-driver-entry-points) |
| Standalone camera storage and output | All five camera routines compared with Fortran | Rust allocates the image, saves or overwrites a pixel, and writes successive frames with custom keywords. Both writers reproduced the original binary and FITS files byte for byte on three frames with different dimensions and channel counts. [Formats and reproduction](docs/PORTING_MATRIX.md#standalone-camera-storage-and-output) |
| Standalone FITS image I/O | Tested against both upstream FITS modules | The optional `grtrans-io/cfitsio` feature reads and writes integer, single- and double-precision images, individual pixel ranges, image extensions and header keywords. All 20 routines in the active Fortran module and all 17 in its historical version have direct reference checks, including both array ranks, null pixels, keyword cards and file deletion. [API and reproduction](docs/PORTING_MATRIX.md#standalone-fits-image-io) |
| Camera fluid arguments and snapshot filenames | All 43 assigned fields compared | The CLI and original Python interface honor the model’s fixed filename width. NUMDISK opens the first 40 bytes. In a six-image comparison, all 864 Stokes values matched Fortran on Linux. The Rust library and Python `run_image` accept longer paths. [Fields, model limits and reproduction](docs/PORTING_MATRIX.md#camera-fluid-arguments-and-filename-widths) |
| Standalone fluid-model inputs | Tested for all 14 Fortran readers | The Rust library reads the original model namelist files. Each field matches a readback from its Fortran module. A PHATDISK calculation that reads both disk groups agreed within 2×10⁻⁶ in flux at four radii and four frequencies. [Files, defaults and reproduction](docs/PORTING_MATRIX.md#standalone-fluid-model-inputs) |
| Standalone geodesics in Python | Tested for standard modes 1, 2 and interactive input | The wheel provides `from geokerr import class_geokerr`. The original Python driver ran unchanged. Nine rectangular and circular camera rays agree with Fortran within 7×10⁻¹⁰ absolute across the defined outputs, with identical turning counts and radial cases. Mode 99 accepts a rectangular or circular camera and can save the chosen settings. [Interface and reproduction](docs/PORTING_MATRIX.md#standalone-geokerr-in-python) |
| Standalone Python plasma modules | Four original imports tested | The wheel provides `calcgmin`, `calc_maxjutt`, `calc_maxcomp` and `sariaf`. The largest relative differences from the original Python extensions were 2.5×10⁻⁹ in Maxwellian coefficients and 1.3×10⁻⁷ in SARIAF profiles. [Interfaces, comparison and conventions](docs/PORTING_MATRIX.md#standalone-python-plasma-modules) |
| Python synchrotron coefficients | All 18 upstream f2py routines exercised | `from polsynchemis import polsynchemis` supports thermal, power-law and binned spectra, Planck emission and writable interpolation tables. Across 402 measured values, the largest relative difference was 2.8×10⁻⁹. [Comparison and output conventions](docs/PORTING_MATRIX.md#python-synchrotron-coefficients) |
| Standalone transfer in Python | All 30 upstream routines exercised | The wheel exposes the original scalar and polarized transfer interface, including writable ray arrays, DELO interval matrices and LSODA diagnostics. On Linux, 1,420 reference values agreed within 1.2×10⁻¹⁶ absolute. The experimental spherical solver takes different adaptive steps on macOS. [Test cases and limits](docs/PORTING_MATRIX.md#standalone-transfer-in-python) |

### Standalone ODEPACK drivers

| Fortran driver | Rust support verified against the original | Reference coverage |
| --- | --- | --- |
| DLSODA | Automatic Adams/BDF switching, dense and banded Jacobians | 104 returns across output tasks, directions and band layouts. A further 240 DLSODA/DLSODAR returns cover Jacobian changes and reducing the equation count during integration. [Continuation results and callback-count difference](docs/PORTING_MATRIX.md#dlsoda-and-dlsodar-continuation) DLSODA and DLSODAR also have 52 workspace comparisons, including an interrupted switch to BDF and retry. [Workspace limits](docs/PORTING_MATRIX.md#dlsoda-and-dlsodar-workspace-limits) |
| DLSODE | Fixed Adams/BDF, all 12 method flags | 96 fixed-configuration returns and 108 continuation returns. Another 120 returns cover exact and undersized work arrays for every method flag. [Workspace limits](docs/PORTING_MATRIX.md#fixed-method-workspace-limits) Tests switch methods and Jacobian layouts, change order limits and reduce the number of equations on the same integration history. |
| DLSODAR | Event detection and continuation, including simultaneous events | 204 returns with event flags and evaluation counts. DLSODAR and DLSODKR can also change the number of monitored events after a root or disable detection. [Event changes and limits](docs/PORTING_MATRIX.md#changing-event-functions-after-a-root) The workspace calculation includes storage for each event function. |
| DLSODI | Dense and banded linearly implicit systems, including a singular mass matrix | 160 returns plus 72 continuation returns, including a reduction from eight active equations to four with simultaneous method and layout changes. [Continuation comparison](docs/PORTING_MATRIX.md#implicit-method-and-layout-changes) · [80 workspace returns](docs/PORTING_MATRIX.md#implicit-workspace-limits) |
| DLSOIBT | Block-tridiagonal implicit systems with both boundary couplings | 144 returns across three block sizes plus 72 continuation returns that change block size or reduce the active equation count from eight to four. [Continuation comparison](docs/PORTING_MATRIX.md#implicit-method-and-layout-changes) · [40 workspace returns](docs/PORTING_MATRIX.md#implicit-workspace-limits) |
| DLSODES | Sparse explicit systems with supplied or inferred structure | 128 solver returns and 36 matrix comparisons. A further 84 returns cover changing the sparse structure, method and corrector, including reductions from eight equations to five and then three. [Continuation results and evaluation-count differences](docs/PORTING_MATRIX.md#dlsodes-sparse-continuation) All five Yale ordering and factorization paths have tests. On eight matrices, all 2,896 workspace probes returned the same status and excess storage as Fortran. [Ordering and storage](docs/PORTING_MATRIX.md#yale-sparse-matrix-ordering) |
| DLSODIS | Sparse implicit systems with all five structure modes | 300 returns, including a system with an algebraic constraint. A further 84 returns matched Fortran exactly on Linux as the mass and Jacobian structures changed and the active equations fell from eight to five to three. The linked comparison documents a difference in the derivative passed to structure-discovery callbacks after a reduction. [Results and callback limits](docs/PORTING_MATRIX.md#dlsodis-sparse-continuation) |
| DLSODPK | Functional, incomplete orthogonalization, GMRES, ordinary and scaled CG, and user-supplied linear solves | 168 returns across Adams and BDF, integration directions and preconditioning sides |
| DLSODKR | Automatic functional/Newton switching, root finding and Krylov solves | 292 returns across all six correctors, time and state events, and Jacobian reuse. A further 28 returns exercise event-count changes and single-step continuation. |

The [porting matrix](docs/PORTING_MATRIX.md#standalone-dlsoda) gives the public APIs, numerical tolerances, reference programs and remaining control options.

Both Krylov drivers can change method, corrector, preconditioning and order limits on an accepted solution. Of 168 returns, 164 matched the unmodified Fortran executable exactly on Linux. Four DLSODKR returns matched a reference with a correction for switching from Newton to functional iteration. [Method changes and numerical differences](docs/PORTING_MATRIX.md#krylov-method-changes)

Both drivers can reduce the active equations from four to three and then one. All 48 returns matched the original on Linux, including event flags across the reductions, step histories, workspace lengths and solver counters. [Equation-count comparison](docs/PORTING_MATRIX.md#reducing-the-krylov-equation-count)

DLSODPK and DLSODKR also report required work-array lengths for all six correctors, including preconditioner storage and event history. Across 192 Fortran returns, both lengths, all 96 short-workspace rejections and all accepted states matched on Linux. [Krylov workspace cases](docs/PORTING_MATRIX.md#krylov-workspace-limits)

DLSODES and DLSODIS report the required real and integer work-array lengths, history position and active matrix structure. All 4,706 integer outputs matched the original on 188 solver returns, including scalar and diagonal systems. [Sparse workspace outputs](docs/PORTING_MATRIX.md#sparse-workspace-outputs)

Both sparse drivers accept the original packed integer matrix descriptions. Across 1,476 calls, Rust and Fortran agreed on which inputs fit, the integer length required and all 568 short-array rejections. The largest state difference was `8.0e-15`. The matrix preprocessing routines also match the original stage and real-word count for all 115,392 tested capacities. [Matrix capacity comparison](docs/PORTING_MATRIX.md#sparse-matrix-preprocessing-with-limited-storage) [Integer inputs and callback differences](docs/PORTING_MATRIX.md#sparse-integer-work-array-inputs)

DLSODES and DLSODIS also accept a real-array length at startup or when changing the system. Across 14,842 calls, every status and reported length matched Fortran, including 6,112 rejections. On 108 DLSODES continuations, the largest state difference was 2.36×10⁻⁶. Forcing Fortran to refresh the matrix factors gave the same Rust states. [Workspace limits, equation reductions and retries](docs/PORTING_MATRIX.md#full-sparse-driver-real-workspace-limits)

With both work-array lengths supplied, DLSODES and DLSODIS matched Fortran on all 17,712 calls. They identified the same first insufficient array and reported the same two lengths on all 13,050 rejections. [Combined work-array limits and retry behavior](docs/PORTING_MATRIX.md#combined-sparse-work-array-limits)

DLSODIS identifies a failed residual during sparse matrix discovery and reports the required work-array lengths. All 64 first-call failures matched the original. For the 112 failures on a perturbed column, the comparison uses a two-line Fortran correction because the original leaves its error flag unset. In 648 additional calls, Rust also identified which came first, a callback failure or a storage limit. [Failure cases and reference correction](docs/PORTING_MATRIX.md#residual-failures-during-sparse-discovery)

When DLSODIS cannot compute the initial derivative, Rust preserves the completed sparse matrix layout and identifies a singular mass matrix or the residual callback that rejected the solve. All 360 failures matched the original workspace lengths, offsets and packed indices. [Initial derivative failures](docs/PORTING_MATRIX.md#failed-dlsodis-initial-derivative)

DLSODI and DLSOIBT can report which pivot or diagonal block made the initial mass matrix singular. The bounded Rust interface also reports a rejected residual and the required work-array sizes. All 112 components of the computed initial derivative matched Fortran on Linux. All 2,464 failure cases matched, including callback counts when workspace was one word short. [Dense, banded and block initialization](docs/PORTING_MATRIX.md#dense-banded-and-block-initial-derivative-failures)

All nine drivers expose the per-equation local error estimate from the last accepted step. All 896 components matched Fortran on 224 returns on Linux, including returns at an event and interpolation to an earlier point within the step. [Local error estimates](docs/PORTING_MATRIX.md#local-error-on-an-accepted-step)

Four drivers also reproduce accepted steps whose timestamps round back to the previous mesh time. All 80 returns matched Fortran for state, step size, counters and status on Linux. [Test conditions and retry behavior](docs/PORTING_MATRIX.md#time-steps-below-machine-resolution)

### Remaining parity work

| Area | Evidence still needed for parity |
| --- | --- |
| Solver diagnostics and work arrays | Compare the remaining high-level solver diagnostics, including combinations of invalid initialization inputs and failures after an accepted step. The standalone sparse matrix routines already have separate storage and error tests. [Sparse matrix comparison](docs/PORTING_MATRIX.md#yale-sparse-matrix-ordering) |
| Simulation inputs | Compare the remaining standalone reader routines. For readers tested on generated snapshots, independent comparisons on production exports are still open. Each model row identifies its data source. [Fluid models and snapshots](#fluid-models-and-snapshots) |
| Analytic plasma and emission | Several simulation-to-plasma conversions and emissivity routines still need individual checks. Direct comparisons cover five analytic fluid samplers, synchrotron fits at their branch boundaries, and constant and thermal-tail source assignment. [Fluid model coverage](#fluid-models-and-snapshots) · [Emissivity coverage](docs/PORTING_MATRIX.md#emissivity) |
| Camera and program interfaces | All driver and I/O definitions have linked checks. The per-ray comparison covers polarized POWERLAW through LSODA at two frequencies and two cutoffs. Other model and solver combinations have the coverage listed in their own feature rows. [Per-ray transfer](docs/PORTING_MATRIX.md#per-ray-transfer-and-source-conversion) |
| Original source coverage | Review the remaining definitions file by file. Link a reproducible comparison for each newly verified behavior and record any input or numerical limit in its workflow row. [Procedure inventory](docs/SOURCE_INVENTORY.md#fortran-procedure-inventory) |

The original `COSMOS` and `MB` initializers are commented out at the pinned revision. `MB09` is a separate active model with snapshot and power-profile comparisons. [Upstream initialization](https://github.com/jadexter/grtrans/blob/c76cb11/fluid.f90#L168) · [MB09 coverage](docs/PORTING_MATRIX.md#mb09-snapshots-and-power-profiles)

## What GRTRANS computes

Polarized images and spectra of emission near spinning black holes:
semi-analytic Kerr geodesics (geokerr), a catalogue of analytic and
numerical fluid models (thin/thick disks, GRMHD dumps, jets, hot spots,
spherical accretion), polarized synchrotron and blackbody emissivities, and
integration of the polarized radiative transfer equation (delo, formal,
lsoda schemes).

**Student lab.** Reproduce a thin-disk reference image, change the viewing angle, and compare the two FITS images on a shared brightness scale. [Run the thin-disk lab](docs/THINDISK_LAB.md)

## Layout

```text
crates/grtrans-core       geometry, Kerr metric, math kernels
crates/grtrans-geodesics  geokerr geodesics, camera, ray sampling
crates/grtrans-physics    fluid models, emissivities
crates/grtrans-transfer   polarized transfer integrators
crates/grtrans-io         inputs, FITS/binary output
crates/grtrans            CLI driver
crates/grtrans-python     PyO3 bindings (optional)
reference/                upstream fixtures + provenance
docs/                     upstream survey, architecture, porting matrix,
                          validation plan, reference results
```

## Validation

These camera tests compare the Rust output on x86-64 Linux with checked-in images and spectra generated by GRTRANS at `c76cb11`. Each error is the sum of absolute differences divided by the sum of absolute Fortran values over the samples listed. A four-Stokes result combines I, Q, U and V. The model tables above give component-by-component errors where measured. [Fixture provenance](docs/REFERENCE_RESULTS.md) · [Kernel and ray comparisons](docs/VALIDATION_PLAN.md#2-test-layers-and-current-results)

| Camera case | Samples compared | Measured error | Regression limit |
| --- | --- | ---: | ---: |
| THINDISK | 100×100 pixels, four Stokes components, 25 frequencies | 1.14e-7 | 1e-2 |
| FFJET | 100×100 pixels, four Stokes components | 3.70e-5 | 1e-2 |
| SPHACC image | 10,000 radial rays, Stokes I, 25 frequencies | 1.51e-4 | 1e-1 |
| SPHACC radial profile | 10,000 radial rays, Stokes I at frequency 15 of 25 | 9.76e-5 | 1e-1 |
| SPHACC spectrum | 25 flux densities integrated over the radial camera | 5.14e-4 | 1e-1 |
| POWERLAW | 200×200 circular camera, four Stokes components | 2.06e-7 | 2e-2 |
| HARM | 150×150 pixels, Stokes I | 5.51e-4 | 1e-2 |
| SARIAF | 100×100 pixels, Stokes I | 2.35e-6 | 1e-2 |

The SPHACC radial profile uses the same frequency as the upstream public regression. The all-frequency comparison checks the full image cube. [Reproduction commands](docs/VALIDATION_PLAN.md#layer-3--end-to-end-reference-problems) · [Transfer-coefficient interpolation](docs/VALIDATION_PLAN.md#3-transfer-integration-the-radtrans_aux-interpolation-quirk)

## Building

```bash
cargo build --release
cargo test
```

Python bindings (optional):

```bash
pip install maturin
maturin develop -m crates/grtrans-python/Cargo.toml
```

## Reproducing the Fortran reference

```bash
scripts/build_upstream.sh /path/to/workdir
GRTRANS_UPSTREAM=/path/to/workdir/upstream \
  python3 scripts/gen_reference.py --outdir reference/fixtures
python3 scripts/verify_fixtures.py
```

To reproduce the two hotspot models and the HARM-family and KORAL plasma comparisons, run the following against the built upstream tree. The driver recompiles the sampled modules with bounds checks. On Linux with GNU Fortran 14, this command reproduced all three committed fixtures byte for byte. Set `FC` to select a GNU Fortran compiler and `CFITSIO_LIBS` if CFITSIO needs a custom link path.

```sh
python3 reference/upstream/regenerate_plasma.py /path/to/workdir/upstream /tmp/grtrans-plasma
for model in hotspot_fluid harm_plasma koral_plasma; do
    cmp "/tmp/grtrans-plasma/$model.txt" "reference/fixtures/fortran/$model.txt" || exit 1
done
cargo test --release -p grtrans-physics --test hotspot_fluid --test harm_plasma --test koral_plasma
```

## License

MIT. This project is a derivative work of GRTRANS
(Copyright (c) 2016 jadexter; MIT License) and preserves its notices —
see `LICENSE`.

## Citation

If you use this software, cite Dexter (2016) and Dexter & Agol (2009); see
`CITATION.cff`.
