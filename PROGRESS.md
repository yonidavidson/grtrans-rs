# Progress log and handoff notes

These notes record earlier development milestones. For current support by model, input format and solver, see the [README feature tables](README.md#fortran-feature-parity), [open parity work](README.md#remaining-parity-work) and [camera measurements](README.md#validation).

## Coverage summary (2026-10-31)

Self-contained coverage is complete:

* **Fluid models (all ported + validated):** THINDISK, FFJET, SPHACC,
  POWERLAW, HARM, SARIAF, PHATDISK, HOTSPOT, SCHNITTMAN, TOY.
* **Emissivities (all self-contained, ported + validated):** BB, FBB, BBPOL,
  lambda, POLSYNCHPL, SYNCHPL, POLSYNCHTH, SYNCHTHAV, BREMS, SYNCHTHBREMS,
  SYNCHTHAVNOABS, HYBRIDTH/HYBRIDPL/HYBRIDTHPL, MAXJUTT, MAXCOMP, INTERP.
* **I/O:** plain binary and FITS output (validated against upstream data and
  the upstream Python reader).
* **Python bindings:** build and reproduce THINDISK at 1.1e-7.

Remaining blocked / open items:

* External simulation dumps (HARM3D, HARMPI, IHARM, KORAL*, MB09, THICKDISK,
  NUMDISK) — data files not shipped upstream.
* INTERPPOL — needs external emissivity tables.
* `lsodasph` — experimental upstream ("in development").
* Time-dependent fluid advance — needs multiple snapshot dumps (only
  `dump040` is shipped).
* Faithful ODEPACK LSODA port — open item; the current stiff-stable
  exponential substitute is validated (matches the exact ODE solution to
  3e-6 on thick pixels) but under-resolves very sharp emission cutoffs
  (use delo/formal for those, VALIDATION_PLAN §3.5).
* Documented upstream defects: PHATDISK uninitialized absorption (§3.4),
  TOY stale aleph/unassigned bb (§3.6), schnittman unassigned convert
  fields (§3.5), `radtrans_aux` one-index shift (reproduced, §3), f32
  literals in BREMS (§3.3), output filenames padded with trailing blanks.


## Camera results recorded at this milestone

Validated end-to-end against regenerated upstream fixtures (Fortran binary
at `jadexter/grtrans` @ `c76cb11`):

| Case | Upstream tolerance | grtrans-rs result |
| --- | --- | --- |
| THINDISK (BBPOL, 4 Stokes, 25 ν) | 1e-2 | 1.2e-7 |
| FFJET (POLSYNCHPL, 4 Stokes) | 1e-2 | 2.9e-4 |
| SPHACC (SYNCHTHAV, image/spectrum) | 1e-1 | 6.3e-4 / 5.2e-4 |
| POWERLAW (POLSYNCHTH, 4 Stokes) | 2e-2 | 6.8e-4 |
| HARM (POLSYNCHTH) | 1e-2 | 4.8e-2 (upstream integrator deviation on spiky data; VALIDATION_PLAN §3.1) |
| SARIAF (POLSYNCHTH) | 1e-2 | 4.1e-3 (upstream LSODA error on thick pixels; VALIDATION_PLAN §3.2) |

Kernel and per-ray fixtures: Bessel (1e-14), Carlson (1e-14), ZROOTS
(1e-13), GEOMU (1e-13), all four emissivity families (≤8.7e-10), geokerr
production path (camera 1e-12, direct ray quantities 1e-11), FFJET fluid
(f32 level), FFJET per-ray geodebug chain.

All 26 cargo test targets pass. The CLI reproduces THINDISK through the full
file→pipeline→binary path (1.1e-7); the PyO3 wheel builds with maturin and
reproduces THINDISK (1.1e-7).

## Milestone: HOTSPOT, SCHNITTMAN, TOY (2026-10-31)

* Ported HOTSPOT (Gaussian spot, four bl06 field models; fixture 1.0e-7,
  POLSYNCHPL end-to-end 1.0e-3), SCHNITTMAN (Cartesian spot; fixture 1.3e-8,
  delo end-to-end 3.0e-7) and TOY (code-comparison toy; toy_vals 1.6e-17,
  four-velocity 6.7e-17, self-consistency end-to-end).
* All self-contained fluid models are now ported (THINDISK, FFJET, SPHACC,
  POWERLAW, HARM, SARIAF, PHATDISK, HOTSPOT, SCHNITTMAN, TOY).
* Documented two more integrator/upstream issues: the lsoda-substitute
  under-resolves very sharp emission cutoffs (use delo/formal there,
  VALIDATION_PLAN §3.5), and TOY's aleph/bb are garbage upstream (documented
  deterministic choices, §3.6).

## Milestone: PHATDISK + INTERP (2026-10-31)

* Ported PHATDISK (Novikov-Thorne multicolor thin disk) and the INTERP
  emissivity: flux-table build, `phatdisk_vals`, Keplerian fluid velocity,
  and `interpemis_noabs` (including its f32 interpolation arithmetic).
* Component fixtures: table 4.4e-22, vals 1.2e-7, fluid 4.3e-18, INTERP
  bit-exact (below-grid clamped vs upstream OOB NaN).
* Found two upstream defects (VALIDATION_PLAN §3.4): the optional-args
  `init_phatdisk` path leaves the table arrays unallocated (segfault), and
  `interpemis_noabs` leaves the absorption columns uninitialized (garbage
  optically-thick image). Upstream's PHATDISK output is therefore not a
  valid reference; we implement the intended no-absorption behavior and use
  a self-consistency end-to-end check. A local upstream patch (namelist-file
  path + thindisk state from fargs) was used to generate/inspect runs.

## Milestone: MAXJUTT/MAXCOMP (2026-10-31)

* Ported the Maxwell-Jüttner/Compton decompositions (`physics::maxwell`):
  weighted polsynchth temperature ladders, including the MAXCOMP
  single-Maxwellian selection. `test_maxwell` fixture 1.1e-12 for all cases.
* Plumbed `otherargs` through `TraceOptions` and the CLI deck mapping
  (`nweights`/`delta` -> epotherargs). MAXJUTT end-to-end on POWERLAW
  (delta=2, 6 weights) matches upstream at 6.6e-4.

## Milestone: six emissivities + HYBRID end-to-end (2026-10-25)

* Ported BREMS, SYNCHTHBREMS, SYNCHTHAVNOABS and HYBRIDTH/HYBRIDPL/HYBRIDTHPL
  (the hybrids are compositions of the already-validated polsynchth/pl).
  `test_emis_extra` fixture: BREMS bit-exact, others <=2e-12; all three
  hybrids also validated end-to-end on POWERLAW (6.8e-4 each).
* Root-caused a systematic ~1.2e-7 BREMS offset to upstream's
  single-precision literals (proton mass `1.67219e-24` and bare fit
  coefficients are f32 in Fortran). Casting them to f32 first reproduces the
  fixture bit-for-bit (VALIDATION_PLAN §3.3).
* Note: `SourceParams::default()` gives p1=0/gmax=0, which is invalid for
  powerlaw emission (pathological K, very slow stiff substepping). Tests that
  use powerlaw emissivities must set p1/p2/gmax explicitly (as FFJET does).

## Milestone: FITS output (2026-10-24)

* Implemented `grtrans::fits::write_fits` (no cfitsio dependency): primary
  pixel-location HDU plus one IMAGE extension per frequency, 2880-byte
  blocks, 80-char cards, big-endian f32. NX/NY/NU are written at positional
  cards 6/7/8 because upstream `grtrans_batch.read_grtrans_output` reads
  them by position. CLI `cflag=1` now writes FITS instead of warning.
* Validated: structural round-trip test, CLI THINDISK FITS vs reference
  (1.14e-7), and astropy + the upstream reader logic (1.14e-7, ab exact).

## Milestone: stiff-stable transfer integrator + SARIAF (2026-10-24)

* Replaced the four-Stokes explicit DP5 substitute with a stiff-stable
  exponential integrator (exact frozen-coefficient update
  `I <- e^{-Kh} I0 + (I-e^{-Kh}) K^{-1} j`, adaptive step doubling). The old
  explicit scheme was unstable on very optically thick rays. FFJET improved
  4.2e-4→2.9e-4, POWERLAW 7.4e-4→6.8e-4.
* Ported SARIAF (semi-analytic RIAF): fluid fixture 2.3e-6, end-to-end 4.1e-3.
* Measured proof (new `lsoda_thick_pixel` test + checked-in fixture): on a
  τ~1e3 SARIAF pixel the port matches an independent exact RK4 solution to
  3.3e-6 while upstream LSODA is 20.7% low. The thick-pixel residual is
  upstream solver error, not a port defect (VALIDATION_PLAN §3.2).
* Upstream quirk noted: with `files.in`, the binary output filename keeps its
  trailing blanks (the output file is literally padded with spaces).

## Key upstream quirks reproduced (do not "fix" them)

1. `radtrans_aux` (radtrans_integrate.f90) interpolates the transfer
   coefficients one sample deeper than the λ bracket. This materially
   shapes the reference images; the port reproduces it in both integrators
   (`transfer::lsoda`) and includes one extra sample beyond the trimmed
   window so the shifted interpolation can reach zero-emission samples.
   Reproducing it improved FFJET 1.7e-2→4.2e-4, SPHACC 1.8e-2→6.3e-4,
   POWERLAW 5.1e-2→7.4e-4.
2. Fortran NaN comparison semantics: `if (max.gt.errtol) goto 1` exits the
   Carlson convergence loops on NaN; the port uses
   `if !(max > errtol) { break; }` in `geokerr::elliptic`. Without this,
   rays with `uf == u2` (a common MUFILL endpoint) loop forever in RF.
3. Unassigned camera arrays: standard=2 leaves TPRARR unassigned; standard=1
   leaves TPMARR/MUFARR unassigned. The port uses 0 deterministically.
4. MUFILL writes up to KEXT elements past the output arrays upstream; the
   port guards those writes (never read upstream).
5. `geodesics.f90` multiplies phi0 by the f32 value of π (`acos(-1.)`);
   reproduced.
6. `get_weight` reads out of bounds for x outside the table; the port clamps
   to the edge interval (f32 variant; affects only innermost SPHACC points).
7. Fortran table literals with a leading decimal point (`.13733`) must be
   parsed as 0.13733 (`scripts/extract_sphacc_tables.py` handles this; a
   naive regex once produced 13733 and a 6500x error).
8. `synchpl`/`synchemis` leave columns 2-4, 6-11 of their 11-column output
   uninitialized; only columns 1/5 are meaningful.

## HARM: done (with a documented deviation)

The HARM reader/interpolation/transforms are ported
(`physics::models::harm`), validated against a dedicated Fortran fixture
(7.6e-6) and at ray level against `debug=1` (j/K/tau to ~1e-3). The image
agrees with the LSODA reference to 4.8e-2; the residual is a measured
upstream integrator behavior on this snapshot's 5-sample emission spike:
the exact solution of the upstream's own dumped coefficients is 2.293e-3
(port's solvers and an independent RK4 agree), while upstream delo/formal
give 2.704968e-3 (bit-identical) and lsoda 2.745e-3. See
`docs/VALIDATION_PLAN.md` §3.1 for the full evidence table. If a future
session wants to chase this further, the next experiment would be to
instrument the upstream's `integrate` to dump the `jj`/`KK` arrays as seen
by the integrators (not just the driver's `e%j`/`e%K`).

## Historical next task: HARM (original handoff notes below)

Goal: reproduce `reference/fixtures/harm/ivals.f64.bin` within 1e-2.

Inputs (from `reference/fixtures/harm/manifest.json`; check it):
`fname='HARM'`, `ename='POLSYNCHTH'`, `nvals=1`, standard=1, nn=[150,150,400],
gridvals=[-15,15,-15,15], uout=0.01, mbh=6.2e8, spin=0.9375, mu=0.6428,
nfreq/fmin/fmax per manifest, `hhfile='dump040'`, `hdfile='dump'`,
`findf=40`, `gmin=1`, `muval=0.25` (check all in the manifest).

The 62 MB `dump040` (formatted, 34 columns × 65536 rows) is in
`~/dev/private/grtrans-rs-work/upstream/dump040`; copy it into
`reference/fixtures/harm/` (like the FFJET binary) so tests are
self-contained.

### Pieces to port (in `fluid_model_harm.f90` + `fluid.f90`)

1. `transformbl2mksh(r, th, x1, x2, h)` (lines 58-71) — BL→MKS coordinate
   transform used by `harm_vals`; note `h` (the MKS flattening) comes from
   the header (header(11) is `gam`; check which header element is `h`:
   `read_harm_data_header` sets `h=header(nhead-1)` with nhead=26 →
   header(25)).
2. `read_harm_data_header` (275-298): reads the first line of `hfile`
   (26 values): nx1, nx2, startx1, startx2, dx1, dx2, asim, gam, h.
3. `read_harm_data_file` (300-408): reads `dfile` + 3-digit index
   (`'dump'//'040'` = `dump040`); first line = 26-value header; then
   `(nx1*nx2)/nx2 = nx1` blocks of `nx2` lines × 34 values. Layout per
   line: cols 1-4 = (x1, x2, r, th) [check: `grid=transpose(data(1:4,:))`,
   `x1_arr=grid(:,1)`, `x2_arr=grid(:,2)`, `r_arr=grid(:,3)`,
   `th_arr=grid(:,4)`], col 5 = rho, col 6 = p, cols 14-17 = u^t,u^r,u^θ,u^φ
   (MKS), cols 22-25 = b (MKS), col 34 = gdet.
   Then: `uks=umksh2uks(u, r_arr, x2_arr, h)` (defined in the same file,
   lines 73-98: ur = r*u^r_mks; dthdx2 = π(1+(1-h)cos(2π x2)); uth =
   u^θ_mks*dthdx2), `u = uks2ubl(uks, r_arr, asim)` (already in
   `grtrans-core::kerr`), same for b, then assign the f64 BL metric.
4. `harm_vals` (100-265): 2D interpolation.
   - `uniqx2 = x2_arr(1:nx2)` (contiguous); `uniqx1 = x1_arr(1:(nx2-1)*nx1+1:nx2)`
     (strided by nx2!); `uniqr = exp(uniqx1)`;
     `uniqth = π*uniqx2 + (1-h)/2*sin(2π uniqx2)`.
   - `transformbl2mksh(zr, theta, x1, x2, h)` per point.
   - `lx1=floor((x1-uniqx1(1))/(uniqx1(nx1)-uniqx1(1))*(nx1-1))+1`;
     `lx2` similarly; clamps: `lx2=max(lx2,1)`; `ux2=min(lx2+1,nx2)`;
     (note: lx1 is NOT clamped upstream — rays outside the grid read
     out-of-bounds; clamp deterministically in Rust and document).
   - pole handling: `dth = uniqth(ux2)-uniqth(lx2)` if ux2≠lx2 else
     `uniqth(1)`; `td=|theta-uniqth(lx2)|/dth`;
     `rd=(zr-uniqr(lx1))/(uniqr(ux1)-uniqr(lx1))`; if
     `uniqr(lx1) <= 1+sqrt(1-a²)` then `rd=1` (nearest neighbour inside
     the horizon-adjacent zone).
   - bilinear interpolation over the 2D indices
     `x1l=(lx1-1)*nx2`, `x1u=(ux1-1)*nx2`, `x2l=lx2-1`, `x2u=ux2-1`.
   - time interpolation: for nt=1 this reduces to the single snapshot
     (check `tindx`/`ttd` logic; `tt = bl2ks(r, t, a) - bl2ks(r(1),0,a)`,
     `tt = -tt + 1e-8`, `tstep` from the data).
5. `get_harm_fluidvars` (fluid.f90:689): calls `harm_vals(x0,a,f%rho,f%p,
   f%b,f%u,f%bmag)`.
6. `convert_fluidvars_harm` (fluid.f90 ~957-973): `scale_sim_units` for
   rho/p/b/u depending on `sp%gminval`; for `gminval>=1` uses `monika_e`
   with `rlow=1/muval-1`, `rhigh=gminval*(1/muval-1)` (same as POWERLAW);
   for gminval<0 the nonthermal b2 model. Read the exact code first.
7. Test: mirror `crates/grtrans/tests/reference_sphacc.rs` (or
   reference_powerlaw.rs for parallelism); fixture layout (npts, nvals,
   nfreq) per the manifest; tolerance 1e-2.

### Pitfalls learned on similar models

- The dump is formatted text; parse with `str::split_whitespace` +
  `f64::parse` (Fortran may write `D` exponents — handle `d`/`D`).
- Preserve f32/f64 narrowing points exactly (declare where upstream's
  variables are `real` vs `real(8)`).
- `harm_vals` arrays `ppi/rhoi/...` are `(size(x0), 2**(ndim+1))` with
  `ndim=2` → 8 corner values; check how they are filled (the loop after the
  index computation) before writing the interpolation.
- Commit after the reader works (a `test_harm_fluid.f90` fixture comparing
  rho/p/b/u at a few hundred points is the fastest way to debug, like
  `test_ffjet_fluid.f90`).

## Then (optional, in order of value)

1. A faithful ODEPACK LSODA port (bit-exactness; the substitute matches the
   exact ODE solution to ~3e-6 on thick pixels, and where it differs from
   upstream LSODA the difference is upstream's own solver error — see
   VALIDATION_PLAN §3.1/§3.2).
2. ~~FITS output~~ — done (`grtrans::fits::write_fits`, cflag=1).
3. ~~Remaining self-contained fluid models~~ — all done (PHATDISK+INTERP,
   TOY, HOTSPOT, SCHNITTMAN, SARIAF). NUMDISK, HARM3D/HARMPI/IHARM/
   KORAL*/MB09/THICKDISK remain blocked on external simulation dumps not
   shipped upstream.
4. Remaining emissivities: BREMS, SYNCHTHBREMS, SYNCHTHAVNOABS, HYBRIDTH/PL/
   THPL, MAXJUTT/MAXCOMP (with calc_maxjutt/calc_maxcomp); INTERP/INTERPPOL
   need external tables.
5. `lsodasph` (experimental upstream, marked "in development").

## How to run everything

```bash
source ~/.cargo/env
cd ~/dev/private/grtrans-rs
cargo test --release --workspace --exclude grtrans-python   # all layers
cargo clippy --workspace --exclude grtrans-python --all-targets  # clean

# Fortran reference regeneration (needs the built upstream):
bash scripts/build_fortran_fixtures.sh ~/dev/private/grtrans-rs-work
python3 scripts/verify_fixtures.py

# Python bindings:
~/.venvs/grtrans/bin/maturin build --release -m crates/grtrans-python/Cargo.toml --out /tmp/wheels
~/.venvs/grtrans/bin/pip install --force-reinstall /tmp/wheels/*.whl
~/.venvs/grtrans/bin/python tests/python/test_python_api.py
```

Upstream work tree: `~/dev/private/grtrans-rs-work/upstream` (patched for
gfortran≥10 namelist placement; `libgrtrans.dylib`, `grtrans` binary, f2py
modules built).
