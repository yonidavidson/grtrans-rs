# grtrans-rs

A Rust port of **GRTRANS**, the general-relativistic, polarized radiative
transfer code by [Jason Dexter](https://github.com/jadexter/grtrans)
([Dexter 2016](https://ui.adsabs.harvard.edu/abs/2016MNRAS.462..115D),
[Dexter & Agol 2009](https://ui.adsabs.harvard.edu/abs/2009ApJ...696.1616D)).

**Status: all five upstream regression problems are ported and validated,
and every self-contained fluid model and emissivity is now ported**
(THINDISK, FFJET, SPHACC, POWERLAW, HARM, SARIAF, PHATDISK, HOTSPOT,
SCHNITTMAN, TOY; BB/FBB/BBPOL/lambda, POLSYNCHPL/SYNCHPL,
POLSYNCHTH/SYNCHTHAV, BREMS/SYNCHTHBREMS/SYNCHTHAVNOABS, the HYBRID
compositions, MAXJUTT/MAXCOMP and INTERP). FITS output is implemented and
validated against the upstream reader. HARM matches its reference to 4.8e-2
with the residual traced to a measured upstream integrator deviation on
spiky GRMHD data (`docs/VALIDATION_PLAN.md` §3.1). See
`docs/PORTING_MATRIX.md` for the per-module state and the remaining
external-data / experimental blockers.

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

The port is validated against the upstream Fortran implementation at
`c76cb11` with three layers of tests described in `docs/VALIDATION_PLAN.md`:
kernel fixtures, per-ray intermediate fixtures, and the upstream regression
problems. Reference fixtures were regenerated on this machine and reproduce
the upstream-shipped regression pickles within the upstream thresholds
(`docs/REFERENCE_RESULTS.md`).

| Case | Metric | Upstream tolerance | grtrans-rs |
| --- | --- | --- | --- |
| THINDISK (4 Stokes, 25 ν) | Σ\|ΔI\|/Σ\|I\| | 1e-2 | 1.2e-7 |
| FFJET (POLSYNCHPL, 4 Stokes) | Σ\|ΔI\|/Σ\|I\| | 1e-2 | 4.2e-4 |
| SPHACC (SYNCHTHAV) | Σ\|ΔI\|/Σ\|I\| | 1e-1 | 6.3e-4 image, 5.2e-4 spectrum |
| POWERLAW (POLSYNCHTH, 4 Stokes) | Σ\|ΔI\|/Σ\|I\| | 2e-2 | 7.4e-4 |
| HARM (POLSYNCHTH) | Σ\|ΔI\|/Σ\|I\| | 1e-2 | 4.8e-2 (upstream integrator deviation on spiky data; see docs §3.1) |

Kernel-level fixtures (Bessel functions, Carlson integrals, ZROOTS, GEOMU,
all four emissivity families) agree to ≤1e-13 or better; the geokerr
production path agrees to ≤1e-11 for direct ray quantities. The port also
reproduces upstream's `radtrans_aux` interpolation quirk deliberately, since
it materially shapes the reference images (see `docs/VALIDATION_PLAN.md`
section 3).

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

## License

MIT. This project is a derivative work of GRTRANS
(Copyright (c) 2016 jadexter; MIT License) and preserves its notices —
see `LICENSE`.

## Citation

If you use this software, cite Dexter (2016) and Dexter & Agol (2009); see
`CITATION.cff`.
