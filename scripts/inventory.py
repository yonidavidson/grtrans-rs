#!/usr/bin/env python3
"""Generate docs/SOURCE_INVENTORY.md from an upstream grtrans checkout.

Usage:
    python3 scripts/inventory.py --upstream /path/to/upstream [--out docs/SOURCE_INVENTORY.md] [--readme README.md]

Line counts are computed live from the checkout so the document is always
consistent with the recorded revision (see docs/UPSTREAM.md).
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

# Descriptive metadata for every upstream source file.
# fields: responsibility | numerical methods / physical assumptions |
#         Rust target crate::module | dependencies
META = {
    # ---- core infrastructure -------------------------------------------------
    "phys_constants.f90": ("Physical constants (CGS)", "h,k,c,e,G,m,mp,msun,sigma_T,sigma_B", "grtrans-core::constants", "-"),
    "math.f90": ("Cumulative trapezoid sums, dot products, Brent root finding", "Brent (zbrent), cumulative trapezoid TSUM", "grtrans-core::math", "-"),
    "interpolate.f90": ("Multilinear interpolation and bracketing helpers", "bilinear/trilinear/quadrilinear interpolation; hunt/locate", "grtrans-core::interpolate", "hunt.f, locate.f, polyvl.f"),
    "class_four_vector.f90": ("Four-vector algebra with stored metric", "10-component symmetric metric storage; raise/lower; inner products", "grtrans-core::four_vector", "-"),
    "kerr.f90": ("Kerr metric, frames, geodesic constants, polarization transport", "BL covariant/contravariant metric, KS metric, LNRF transforms, uks2ubl, bl2ks, calcg, calc_nullp, Walker-Penrose transport, comoving orthonormal frame, Maxwell-Juttner utilities", "grtrans-core::kerr", "class_four_vector, math, phys_constants"),
    "bessel.f90": ("Modified Bessel functions", "Piecewise polynomial approximations for I0/I1 and K0/K1, upward Kn recurrence and masked Horner evaluation", "grtrans-core::bessel", "-"),
    "chandra_tab24.f90": ("Chandrasekhar (1960) table 24 polarization loading/interpolation", "Table interpolation of degree of polarization vs viewing angle", "grtrans-core::chandra", "ch24_vals.txt"),
    "calcgmin.f90": ("Minimum Lorentz factor and normalization for thermal electron tails", "Parametric fit", "grtrans-physics::fluid and Python calcgmin.calc_gmin", "-"),
    "calc_maxjutt.f90": ("Weighted Maxwellian synchrotron coefficients", "Normalized mixture on a geometric temperature ladder", "grtrans-physics::maxwell and Python calc_maxjutt", "polsynchemis"),
    "calc_maxcomp.f90": ("Maxwellian component emission", "Select one component while retaining total absorption and rotation", "grtrans-physics::maxwell and Python calc_maxcomp", "polsynchemis"),
    "geokerr_wrapper.f": ("geokerr Kerr geodesic solver (Dexter & Agol 2009)", "Semi-analytic geodesics via elliptic integrals and Jacobi elliptic functions; camera initialization; turning-point bookkeeping", "grtrans-geodesics::geokerr", "SNCNDN, ZROOTS, LAGUER (self-contained)"),
    "hunt.f": ("Monotonic-array bracketing (NR-style)", "Bisection from an initial guess", "grtrans-core::interpolate", "-"),
    "locate.f": ("Monotonic-array bracketing (NR-style)", "Bisection", "grtrans-core::interpolate", "-"),
    "polint.f": ("Polynomial interpolation", "Newton divided differences", "grtrans-core::interpolate::polint", "-"),
    "polyvl.f": ("Polynomial value/derivative evaluation", "Newton products and derivatives", "grtrans-core::interpolate::polyvl", "-"),
    # ---- radiative transfer --------------------------------------------------
    "rad_trans.f90": ("Radiation-transfer object and integrator dispatch", "iname -> iflag mapping", "grtrans-transfer::rad_trans", "grtrans_inputs"),
    "radtrans_integrate.f90": ("Polarized transfer equation integration", "Del Zanna & Bucciantini (2002) scheme; formal solution; RHS/Jacobian for LSODA; optical-depth quadrature; 4x4 matrix inversion", "grtrans-transfer and Python radtrans_integrate.radtrans_integrate", "odepack, interpolate, math"),
    "odepack.f90": ("LSODA wrapper", "calls ODEPACK LSODA (F77)", "grtrans-transfer::lsoda", "opkda1.f, opkda2.f, opkdmain.f"),
    "odepack_aux.f": ("LSODA auxiliary glue (F77)", "legacy interface", "grtrans-transfer::lsoda", "-"),
    "opkda1.f": ("ODEPACK driver/stepper (F77)", "ODEPACK step, Jacobian, interpolation, linear algebra and sparse-solver support", "grtrans-transfer::odepack (DSTODE, DSTODA, DSTODI, DAINVG, DPREPJI, DAIGBT, DPJIBT, DDECBT, DSOLBT, DINTDY, DRCHEK, DROOTS, DSTODPK and preconditioned Krylov solvers, implicit sparse preprocessing and Jacobians, sparse grouping, minimum-degree ordering and LDU subset)", "-"),
    "opkda2.f": ("ODEPACK linear solvers (F77)", "LINPACK and BLAS dense/banded routines", "grtrans-transfer::odepack (dense and banded solves used by DLSODA)", "-"),
    "opkdmain.f": ("ODEPACK core solver (F77)", "Nine public ODEPACK drivers including DLSODA", "grtrans-transfer::odepack (DLSODE, DLSODA, DLSODAR, DLSODI, DLSOIBT, DLSODES, DLSODIS, DLSODPK and DLSODKR; additional optional controls outstanding)", "-"),
    # ---- emissivity ----------------------------------------------------------
    "emis.f90": ("Emissivity dispatch and blackbody/table models", "BB/FBB, INTERP, RHO, hybrid composition; relativistic invariants; Faraday rotation of coefficients", "grtrans-physics::emissivity", "polsynchemis, math, chandra_tab24, calc_maxjutt, calc_maxcomp"),
    "polsynchemis.f90": ("Polarized synchrotron emission/absorption", "Melrose (1983)/Dexter (2011) coefficients; thermal (Maxwell-Juttner) and power-law distributions; background subtraction (MAXCOMP/MAXJUTT)", "grtrans-physics::polsynch and Python polsynchemis.polsynchemis", "phys_constants, bessel"),
    "interpolate_aux.f": ("Include unit for interpolation support", "compiles hunt, polint, polyvl and locate", "grtrans-core", "hunt.f, polint.f, polyvl.f, locate.f"),
    # ---- fluid models --------------------------------------------------------
    "fluid.f90": ("Fluid-model dispatch and geometry of the emitting region", "model selection, coordinate transforms, cgs conversion, source parameters per model", "grtrans-physics::fluid", "class_four_vector, phys_constants, interpolate, kerr, all fluid_model_*"),
    "fluid_model_thindisk.f90": ("NT73/Page-Thorne thin disk", "analytic NT73 solution, Krolik flux function", "grtrans-physics::models::thindisk", "kerr"),
    "fluid_model_phatdisk.f90": ("Dexter & Agol (2011) inhomogeneous disk", "log-normal temperature table, blackbody convolution", "grtrans-physics::models::phatdisk", "fluid_model_thindisk, math, interpolate"),
    "fluid_model_numdisk.f90": ("Numerical thin-disk temperature table", "read/interpolate T_eff(r,phi)", "grtrans-physics::models::numdisk", "fluid_model_thindisk, interpolate"),
    "fluid_model_hotspot.f90": ("Orbiting hot spot (Broderick & Loeb 2005/2006)", "Keplerian spot, power-law emissivity", "grtrans-physics::models::hotspot", "kerr, fluid_model_thindisk"),
    "fluid_model_hotspot_schnittman.f90": ("Orbiting hot spot (Schnittman & Bertschinger 2004)", "Keplerian spot", "grtrans-physics::models::schnittman", "kerr"),
    "fluid_model_sphacc.f90": ("Bondi/Michel spherical accretion", "semi-analytic GR accretion solution with numerical radial table", "grtrans-physics::models::sphacc", "interpolate, kerr"),
    "fluid_model_ffjet.f90": ("Broderick & Loeb (2009) jet", "semi-analytic jet on a conical grid", "grtrans-physics::models::ffjet", "interpolate, kerr"),
    "fluid_model_powerlaw.f90": ("Power-law test flow", "analytic density/temperature profiles", "grtrans-physics::models::powerlaw", "phys_constants"),
    "fluid_model_sariaf.f90": ("Semi-analytic radiatively inefficient accretion flow", "Broderick et al. and Broderick-Loeb prescriptions", "grtrans-physics::models::sariaf and Python sariaf.fluid_model_sariaf", "phys_constants"),
    "fluid_model_toy.f90": ("Toy test model", "analytic", "grtrans-physics::models::toy", "phys_constants"),
    "fluid_model_harm.f90": ("HARM GRMHD 2D data reader", "formatted dump IO; KS<->BL; LNRF velocity reconstruction", "grtrans-physics::models::harm", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_harm3d.f90": ("HARM3D GRMHD 3D data reader", "binary and formatted dump IO, trilinear interpolation", "grtrans-physics::models::harm3d", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_harmpi.f90": ("HARM-pi GRMHD data reader", "binary dump IO, primitive recovery", "grtrans-physics::models::harmpi", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_iharm.f90": ("iharm GRMHD data reader", "binary dump IO", "grtrans-physics::models::iharm", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_koral.f90": ("KORAL GRMHD 2D data reader", "formatted snapshots and electron bins", "grtrans-physics::models::koral", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_koral3d.f90": ("KORAL3D GRMHD data reader", "formatted 3D snapshots and electron-bin headers", "grtrans-physics::models::koral", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_mb09.f90": ("McKinney & Blandford (2009) GRMHD data reader", "binary dump IO", "grtrans-physics::models::mb09", "class_four_vector, interpolate, kerr, math"),
    "fluid_model_thickdisk.f90": ("Thick-disk GRMHD composite model", "field-line dumps, shell profiles and jet/wind diagnostics", "grtrans-physics::models::thickdisk", "class_four_vector, interpolate, kerr, math"),
    # ---- driver / IO / camera ------------------------------------------------
    "geodesics.f90": ("Geodesic sampling and geokerr orchestration", "per-pixel geokerr call, BL coordinates, wave vectors, formatted ray input and interpolation", "grtrans-geodesics::rays and tabulated", "class_four_vector, interpolate, kerr, geokerr_wrapper.f"),
    "class_geokerr.f90": ("geokerr f2py wrapper object", "state for f2py driver", "grtrans-python wheel: geokerr.class_geokerr", "geokerr_wrapper.f"),
    "camera.f90": ("Camera storage and output", "allocation, pixel writes, release, binary and FITS frame writers", "grtrans::camera", "fits.f90"),
    "read_inputs.f90": ("Input namelist parsing", "84 fields across six namelists, numeric sections and fixed-width character substrings", "grtrans::inputs", "-"),
    "grtrans_driver.f90": ("Per-ray driver: fluid, emissivity, transfer, output", "invariant scaling j*g^2, K/g; optical depth; LSODA/delo/formal dispatch; debug quantities", "grtrans-driver (crate `grtrans`)", "all of the above"),
    "pgrtrans.f90": ("f2py entry point / run orchestration", "loops over mu, calls grtrans_driver with OpenMP", "grtrans-python", "grtrans_driver"),
    "grtrans.f90": ("Input-file entry point", "read inputs, run, save", "grtrans CLI", "pgrtrans, read_inputs"),
    "grtrans_program.f90": ("Main program reading files.in", "namelist files: ifile/ofile", "grtrans CLI", "grtrans.f90"),
    "fits.f90": ("Standalone FITS image IO via CFITSIO", "image headers, numeric and string keys, typed array reads/writes, extensions and null replacements", "grtrans-io::fits (optional cfitsio feature)", "cfitsio"),
    "fits_prealwin_07102014.f90": ("Historical FITS module (outside the upstream build)", "40-character filenames and the earlier keyword interface; native three-image file matches the active module", "grtrans-io::fits", "cfitsio"),
    "emis_old.f90": ("Historical emissivity module outside the build", "12 selectors, temperature ratio, full opacity assignment, redshift and optical depth", "grtrans-physics::emissivity and polsynch", "math, polsynchemis, chandra_tab24"),
    # ---- tests (Fortran) -----------------------------------------------------
    "test_kerr.f90": ("Public Kerr ray diagnostic", "single-ray polarization and frame residuals", "grtrans example kerr_diagnostic", "geodesics, fluid, kerr"),
    "test_harm.f90": ("HARM reader check", "prints fluid values", "grtrans-physics tests (fixtures)", "fluid_model_harm"),
    "test_ffjet.f90": ("FFJET reader check", "prints fluid values", "grtrans-physics tests (fixtures)", "fluid_model_ffjet"),
    "test_hotspot.f90": ("Hotspot model check", "prints fluid values", "grtrans-physics tests (fixtures)", "fluid_model_hotspot"),
    # ---- Python --------------------------------------------------------------
    "grtrans_batch.py": ("Python driver: builds inputs, runs binary, reads FITS output", "-", "scripts/gen_reference.py equivalent", "numpy, astropy, pgrtrans"),
    "run_grtrans_test_problems_public.py": ("Regression driver for the six shipped fixtures", "-", "tests/reference", "numpy"),
    "unit_tests_public.py": ("Small standalone checks", "-", "tests", "numpy"),
    "unit_tests_integration.py": ("Integration checks of transfers", "-", "tests", "numpy"),
    "simple_radtrans_integrate_tests.py": ("Transfer-equation checks", "-", "tests", "numpy"),
    "analytic_pol_rad_trans.py": ("Analytic comparison solution for polarized transfer", "Degl'Innocenti-style analytic solution", "tests/reference", "numpy"),
    "namelist.py": ("Namelist writer used by the Python driver", "-", "grtrans-io::inputs (writer)", "-"),
    "geokerr_interface.py": ("Python wrapper of geokerr via f2py", "-", "upstream driver runs against Rust wheel", "geokerr module"),
    "read_geodebug_file.py": ("geodebug.out reader (debug mode)", "-", "debug tooling", "numpy"),
    "pgriter.py": ("Parallel job submission helper (cluster-specific)", "-", "- (not ported)", "python"),
    "pgrface.py": ("Parallel job submission helper (cluster-specific)", "-", "- (not ported)", "python"),
    "ppslave.py": ("Parallel job submission helper (cluster-specific)", "-", "- (not ported)", "python"),
    "ray_integrate.py": ("Ray-integration development script", "-", "not ported (development script)", "numpy"),
    "synch_integrate.py": ("Synchrotron-integration development script", "-", "not ported (development script)", "numpy"),
    "emitter_observer.py": ("Emitter-observer development script", "-", "not ported (development script)", "numpy"),
    "quick_radtrans_integrate_test.py": ("Quick transfer test", "-", "not ported (development script)", "numpy"),
    "radtrans_integrate_delo_harm_test.py": ("Delo integrator development test", "-", "not ported (development script)", "numpy"),
    "commit_grtrans.py": ("Upstream commit helper", "-", "not ported", "-"),
}

CATEGORIES = [
    ("Core infrastructure", ["phys_constants.f90", "math.f90", "interpolate.f90", "class_four_vector.f90", "kerr.f90", "bessel.f90", "chandra_tab24.f90", "calcgmin.f90", "calc_maxjutt.f90", "calc_maxcomp.f90", "hunt.f", "locate.f", "polint.f", "polyvl.f"]),
    ("Geodesics", ["geokerr_wrapper.f", "geodesics.f90", "class_geokerr.f90", "camera.f90"]),
    ("Emissivity", ["emis.f90", "polsynchemis.f90", "emis_old.f90"]),
    ("Radiative transfer", ["rad_trans.f90", "radtrans_integrate.f90", "odepack.f90", "odepack_aux.f", "opkda1.f", "opkda2.f", "opkdmain.f"]),
    ("Fluid models", ["fluid.f90", "fluid_model_thindisk.f90", "fluid_model_phatdisk.f90", "fluid_model_numdisk.f90", "fluid_model_hotspot.f90", "fluid_model_hotspot_schnittman.f90", "fluid_model_sphacc.f90", "fluid_model_ffjet.f90", "fluid_model_powerlaw.f90", "fluid_model_sariaf.f90", "fluid_model_toy.f90", "fluid_model_harm.f90", "fluid_model_harm3d.f90", "fluid_model_harmpi.f90", "fluid_model_iharm.f90", "fluid_model_koral.f90", "fluid_model_koral3d.f90", "fluid_model_mb09.f90", "fluid_model_thickdisk.f90"]),
    ("Driver, IO, program", ["grtrans_driver.f90", "pgrtrans.f90", "grtrans.f90", "grtrans_program.f90", "read_inputs.f90", "fits.f90", "fits_prealwin_07102014.f90", "interpolate_aux.f"]),
    ("Fortran tests", ["test_kerr.f90", "test_harm.f90", "test_ffjet.f90", "test_hotspot.f90"]),
    ("Python drivers and tests", ["grtrans_batch.py", "run_grtrans_test_problems_public.py", "unit_tests_public.py", "unit_tests_integration.py", "simple_radtrans_integrate_tests.py", "analytic_pol_rad_trans.py", "namelist.py", "geokerr_interface.py", "read_geodebug_file.py", "pgriter.py", "pgrface.py", "ppslave.py", "ray_integrate.py", "synch_integrate.py", "emitter_observer.py", "quick_radtrans_integrate_test.py", "radtrans_integrate_delo_harm_test.py", "commit_grtrans.py"]),
]


FORTRAN_SUFFIXES = {".f", ".f90", ".f95", ".for", ".f77"}


def read_sources(up: Path, commit: str) -> dict[str, str]:
    suffixes = FORTRAN_SUFFIXES | {".py"}
    if not commit:
        return {p.relative_to(up).as_posix(): p.read_text() for p in up.rglob("*")
                if p.is_file() and p.suffix.lower() in suffixes}
    # A compiled checkout can contain generated f2py wrappers and local patches.
    # Read tracked blobs so the source links and line numbers remain reproducible.
    names = subprocess.check_output(["git", "ls-tree", "-r", "-z", "--name-only", commit], cwd=up)
    paths = sorted(name.decode() for name in names.split(b"\0") if name)
    return {name: subprocess.check_output(["git", "show", f"{commit}:{name}"], cwd=up).decode()
            for name in paths if Path(name).suffix.lower() in suffixes}


# These names have individual comparisons against the original procedures.
# Add entries with their evidence when an individual check is reconciled.
DIRECT_CHECKS = {
    "grtrans_program.f90": [("call_grtrans", "crates/grtrans/tests/surface_transfer.rs")],
    "grtrans.f90": [("grtrans_run", "crates/grtrans/tests/surface_transfer.rs")],
    "grtrans_driver.f90": [
        ("grtrans_driver", "crates/grtrans/tests/per_ray_driver.rs"),
        ("convert_model", "crates/grtrans/tests/fluid_emission_conversion.rs"),
        ("transpol grtrans_compute_intensity", "crates/grtrans/tests/surface_transfer.rs"),
    ],
    "rad_trans.f90": [("initialize_rad_trans del_rad_trans", "crates/grtrans/tests/rad_trans_state.rs")],
    "pgrtrans.f90": [("grtrans_main del_pgrtrans_data", "tests/python/test_pgrtrans_api.py")],
    "camera.f90": [("initialize_raytrace_camera save_raytrace_camera_pixel del_raytrace_camera write_raytrace_camera kwrite_raytrace_camera", "crates/grtrans/tests/camera_storage.rs")],
    "fluid_model_powerlaw.f90": [("init_powerlaw powerlaw_vals", "crates/grtrans-physics/tests/analytic_profiles.rs")],
    "fluid_model_sphacc.f90": [("init_sphacc sphacc_vals sphacc_vals%temper sphacc_vals%vel", "crates/grtrans-physics/tests/analytic_profiles.rs")],
    "fluid_model_toy.f90": [("init_toy toy_vals", "crates/grtrans-physics/tests/analytic_profiles.rs")],
    "fluid.f90": [
        ("get_harm_fluidvars", "crates/grtrans-physics/tests/harm_fixture.rs"),
        ("get_iharm_fluidvars get_harm3d_fluidvars get_mb09_fluidvars get_thickdisk_fluidvars", "crates/grtrans-physics/tests/grmhd_window.rs"),
        ("get_koral_fluidvars", "crates/grtrans-physics/tests/koral_window.rs"),
        ("get_koral3d_fluidvars", "crates/grtrans-physics/tests/koral_volume_electrons.rs"),
        ("get_harmpi_fluidvars", "crates/grtrans-physics/tests/harmpi_window.rs"),
        ("advance_fluid_timestep", "crates/grtrans-physics/tests/harmpi_window.rs"),
        ("get_numdisk_fluidvars get_phat_fluidvars get_ffjet_fluidvars", "crates/grtrans-physics/tests/tabulated_fluid_samples.rs"),
        ("assign_fluid_args", "crates/grtrans/tests/fluid_arguments.rs"),
        ("initialize_fluid_model del_fluid_model load_fluid_model unload_fluid_model "
         "get_fluid_vars_single get_fluid_vars_arr get_thindisk_fluidvars get_powerlaw_fluidvars "
         "get_sariaf_fluidvars get_toy_fluidvars get_sphacc_fluidvars",
         "crates/grtrans-physics/tests/analytic_fluid_dispatch.rs"),
        ("convert_fluid_vars_arr convert_fluidvars_phatdisk assign_source_params_type initialize_source_params "
         "assign_source_params del_source_params", "crates/grtrans/tests/fluid_emission_conversion.rs"),
        ("convert_fluidvars_koral", "crates/grtrans-physics/tests/koral_plasma.rs"),
        ("scale_sim_units andrew_sigcut convert_fluidvars_harm convert_fluidvars_harm3d convert_fluidvars_harmpi convert_fluidvars_iharm",
         "crates/grtrans-physics/tests/harm_plasma.rs"),
        ("charles_e monika_e_orig monika_e ressler_e werner_e nonthermale_b2 convert_fluidvars_thickdisk convert_fluidvars_mb09",
         "crates/grtrans-physics/tests/electron_heating.rs"),
    ],
    "fluid_model_iharm.f90": [
        ("iharm_vals initialize_iharm_model load_iharm_data update_iharm_data init_iharm_data del_iharm_data",
         "crates/grtrans-physics/tests/grmhd_window.rs"),
        ("init_iharm_grid_data del_iharm_grid_data", "crates/grtrans-physics/tests/iharm_grid.rs"),
        ("read_iharm_data_header read_iharm_grid_file calcthmmks calcthmksh", "crates/grtrans-physics/tests/iharm_grid.rs"),
        ("read_iharm_data_file", "crates/grtrans-physics/tests/iharm_snapshot.rs"),
        ("findx2iharm_array findx2mksh findx2mmks transformbl2mksh transformbl2mmks umksh2uks ummks2uks", "crates/grtrans-physics/tests/iharm_coordinates.rs"),
    ],
    "chandra_tab24.f90": [("load_chandra_tab24 interp_chandra_tab24 del_chandra_tab24", "tests/python/test_chandra_table.py")],
    "test_kerr.f90": [("test_kerr", "crates/grtrans/examples/kerr_diagnostic.rs")],
    "test_hotspot.f90": [("testhotspot", "crates/grtrans/examples/fluid_plane.rs")],
    "fluid_model_hotspot_schnittman.f90": [
        ("init_schnittman_hotspot advance_schnittman_hotspot_timestep schnittman_hotspot_vals",
         "crates/grtrans-physics/tests/hotspot_fluid.rs"),
    ],
    "fluid_model_hotspot.f90": [("init_hotspot advance_hotspot_timestep hotspot_vals", "crates/grtrans-physics/tests/hotspot_signed.rs")],
    "test_ffjet.f90": [("testffjet", "crates/grtrans/examples/fluid_plane.rs")],
    "test_harm.f90": [("testharm", "crates/grtrans/examples/fluid_plane.rs")],
    "math.f90": [("dot_product_arr tsum cum_sum zbrent zbrent_array", "crates/grtrans-core/tests/math_operations.rs")],
    "polint.f": [("polint", "crates/grtrans-core/tests/interpolation_kernels.rs")],
    "polyvl.f": [("polyvl", "crates/grtrans-core/tests/interpolation_kernels.rs")],
    "locate.f": [("locate dlocate", "crates/grtrans-core/tests/interpolation_kernels.rs")],
    "hunt.f": [("hunt dhunt", "crates/grtrans-core/tests/interpolation_kernels.rs")],
    "interpolate.f90": [
        ("get_weight dget_weight get_weight_indx get_weight_arr bilininterp dbilininterp "
         "trilininterp dtrilininterp quadlininterp dquadlininterp", "crates/grtrans-core/tests/interpolation_kernels.rs"),
    ],
    "odepack.f90": [("lsoda_basic lsoda_err", "crates/grtrans-transfer/tests/lsoda_time_grid.rs")],
    "opkda2.f": [
        ("xerrwd xsetf xsetun ixsav iumach", "crates/grtrans-transfer/tests/odepack_controls.rs"),
        ("dgefa dgesl dgbfa dgbsl", "crates/grtrans-transfer/tests/odepack_linpack.rs"),
        ("daxpy dcopy ddot dnrm2 dscal idamax", "crates/grtrans-transfer/tests/odepack_blas.rs"),
    ],
    "fluid_model_harmpi.f90": [
        ("harmpi_vals initialize_harmpi_model load_harmpi_data advance_harmpi_timestep update_harmpi_data "
         "init_harmpi_data del_harmpi_data init_harmpi_grid_data del_harmpi_grid_data", "crates/grtrans-physics/tests/harmpi_window.rs"),
        ("ftr ftrgen fangle limlin limlin_array mins mins_single maxs minmaxs to1stquadrant "
         "func1 func2 sinth0 th2in sinth1in thetaofx2 read_bl3_vars", "crates/grtrans-physics/src/models/harmpi/bl3.rs"),
        ("calcrmks calcrmks_single findx1mks findx1mks_array calcthmksbl3 calcth_cylindrified "
         "findx2mksbl3 transformbl2mksbl3 umks2uksbl3", "crates/grtrans-physics/tests/harmpi_bl3_coordinates.rs"),
        ("findx2harmpi findx2harmpi_array transformbl2mksh umksh2uks", "crates/grtrans-physics/tests/harmpi_coordinates.rs"),
        ("read_harmpi_data_file", "crates/grtrans-physics/tests/harmpi_snapshot.rs"),
        ("read_harmpi_data_header", "crates/grtrans-physics/tests/harmpi_header.rs"),
        ("read_harmpi_grid_file", "crates/grtrans-physics/tests/harmpi_grid.rs"),
    ],
    "fluid_model_koral.f90": [
        ("koral_vals initialize_koral_model load_koral_data advance_koral_timestep update_koral_data init_koral_data del_koral_data",
         "crates/grtrans-physics/tests/koral_window.rs"),
        ("transformbl2mksh3 transformmksh32bl", "crates/grtrans-physics/tests/koral_coordinates.rs"),
        ("read_koral_data_header", "crates/grtrans-physics/tests/koral_headers.rs"),
        ("read_koral_data_file", "crates/grtrans-physics/tests/koral_dumps.rs"),
    ],
    "fluid_model_koral3d.f90": [
        ("transformbl2mksh3 transformmksh32bl", "crates/grtrans-physics/tests/koral_coordinates.rs"),
        ("read_koral3d_data_header", "crates/grtrans-physics/tests/koral_headers.rs"),
        ("read_koral3d_data_file", "crates/grtrans-physics/tests/koral_dumps.rs"),
        ("initialize_koral3d_model koral3d_vals load_koral3d_data advance_koral3d_timestep update_koral3d_data init_koral3d_data del_koral3d_data", "crates/grtrans-physics/tests/koral_volume_electrons.rs"),
    ],
    "fluid_model_harm.f90": [
        ("advance_harm_timestep update_harm_data init_harm_data del_harm_data", "tests/python/test_harm_moving.py"),
        ("findx2harm transformbl2mksh umksh2uks", "crates/grtrans-physics/tests/harm_coordinates.rs"),
        ("read_harm_data_header read_harm_data_file initialize_harm_model load_harm_data harm_vals",
         "crates/grtrans-physics/tests/harm_fixture.rs"),
    ],
    "fluid_model_harm3d.f90": [
        ("harm3d_vals initialize_harm3d_model load_harm3d_data advance_harm3d_timestep update_harm3d_data init_harm3d_data del_harm3d_data",
         "crates/grtrans-physics/tests/grmhd_window.rs"),
        ("read_harm3d_data read_harm3d_data_file", "crates/grtrans-physics/tests/harm3d_snapshot.rs"),
        ("read_harm3d_data_header read_harm3d_grid_file findx2harm transformbl2mksh umksh2uks",
         "crates/grtrans-physics/tests/harm3d_grid.rs"),
    ],
    "kerr.f90": [
        ("surf_integral th_integral ph_integral", "crates/grtrans-core/src/kerr.rs"),
        ("ledd calc_rms krolikc uks2ubl bl2ks_time bl2ks_phi bl2ks_time_single bl2ks_phi_single "
         "calcg calc_kb_ang calc_nullp blmetric_con_real ksmetric_cov blmetric_con blmetric_cov_real "
         "blmetric_cov lnrf_frame lnrf_frame_real lnrf_frame_inv lnrf_frame_inv_real transport_perpk "
         "comoving_ortho comoving_ortho_debug comoving_ortho_core comoving_ortho_debug_old "
         "calc_polar_psi calc_polvec calc_kappapw calc_u0 calc_rms_constants calc_plunging_vel rms_vel",
         "crates/grtrans-core/tests/kerr_operations.rs"),
    ],
    "bessel.f90": [
        ("besselk besselk0 besselk1 besseli0 besseli1", "crates/grtrans-core/src/bessel.rs"),
        ("poly poly_msk", "crates/grtrans-core/tests/bessel_limits.rs"),
    ],
    "read_inputs.f90": [("read_inputs delete_inputs", "crates/grtrans/tests/namelist.rs")],
    "phys_constants.f90": [("phys_constants_dummy", "crates/grtrans-core/src/constants.rs")],
    "geokerr_wrapper.f": [
        ("geor", "crates/grtrans-geodesics/tests/inverse_radius.rs"),
        ("ellphitmu calcphitmusym calcphitmuasym", "crates/grtrans-geodesics/tests/angular_integrals.rs"),
        ("phifnkerr tfnkerr", "crates/grtrans-geodesics/tests/geokerr_critical.rs"),
        ("initialize_camera_geokerr", "crates/grtrans-geodesics/tests/camera_initialization.rs"),
        ("findmroots indep_muf asech calcimuasym calcimuasymf calcimusym calcimusymf sncndn gauleg",
         "crates/grtrans-geodesics/tests/polar_motion.rs"),
        ("rf rc rd rj", "crates/grtrans-geodesics/tests/elliptic_fixture.rs"),
        ("ellcubicreal ellcubiccomplex ellquarticreal ellquarticcomplex elldoublecomplex geophitime",
         "crates/grtrans-geodesics/tests/geokerr_quartic.rs"),
        ("laguer", "crates/grtrans-geodesics/tests/laguer_fixture.rs"),
        ("zroots", "crates/grtrans-geodesics/tests/zroots_fixture.rs"),
        ("geomu", "crates/grtrans-geodesics/tests/geomu_fixture.rs"),
        ("geokerr", "crates/grtrans-geodesics/tests/geokerr_fixture.rs"),
    ],
    "opkda1.f": [
        ("dsrcom dsrcms dsrcma dsrcar dsrcpk dsrckr", "crates/grtrans-transfer/tests/ode_common_blocks.rs"),
        ("droots", "crates/grtrans-transfer/tests/ode_root_brackets.rs"),
        ("drchek", "crates/grtrans-transfer/tests/ode_event_checks.rs"),
        ("dpkset dsetpk dsolpk dspiom dspigmr dpcg dpcgs dusol datv datp", "crates/grtrans-transfer/tests/ode_krylov_operators.rs"),
        ("dprepj dprja dsolsy", "crates/grtrans-transfer/src/odepack/chord_reference.rs"),
        ("dprjs dsolss dprepji dpjibt dainvgs dprjis", "crates/grtrans-transfer/src/odepack/implicit/sparse/matrix_reference.rs"),
        ("dlhin", "crates/grtrans-transfer/tests/ode_initial_step.rs"),
        ("dumach dumsum", "crates/grtrans-transfer/tests/odepack_controls.rs"),
        ("dhefa dhesl dheqr dhels dorthog", "crates/grtrans-transfer/tests/hessenberg.rs"),
        ("dewset dvnorm dmnorm dfnorm dbnorm", "crates/grtrans-transfer/tests/odepack_norms.rs"),
        ("dcfode dintdy", "crates/grtrans-transfer/tests/odepack_history.rs"),
        ("ddecbt dsolbt dslsbt", "crates/grtrans-transfer/tests/ode_block_factors.rs"),
        ("dainvg daigbt", "crates/grtrans-transfer/tests/fixed_initial_derivative.rs"),
        ("dstode dstoda dstodpk dstoka dstodi", "crates/grtrans-transfer/tests/ode_local_error.rs"),
        ("diprep dprep", "crates/grtrans-transfer/tests/dlsodes/continuation.rs"),
        ("diprepi dprepi", "crates/grtrans-transfer/tests/dlsodis/continuation.rs"),
        ("cntnzu", "crates/grtrans-transfer/tests/sparse_preprocess.rs"),
        ("jgroup", "crates/grtrans-transfer/tests/sparse_matrix.rs"),
        ("md mdi mdm mdp mdu", "crates/grtrans-transfer/src/odepack/sparse/order/tests.rs"),
        ("odrv sro", "crates/grtrans-transfer/tests/sparse_order.rs"),
        ("cdrv nnfc nnsc nntc", "crates/grtrans-transfer/tests/yale_driver.rs"),
        ("nsfc adjlr", "crates/grtrans-transfer/tests/sparse_symbolic.rs"),
        ("nroc", "crates/grtrans-transfer/tests/sparse_permutations.rs"),
    ],
    "class_geokerr.f90": [("call_geokerr init_pix_data del_pix_data init_geokerr_data del_geokerr_data pixel",
                            "tests/python/test_geokerr_api.py")],
    "class_four_vector.f90": [(
        "four_vector_size add_double_to_four_vector add_four_vector assign copy_four_vector "
        "delete_four_vector dot_four_vector lower lower_arr equal_double is_equal_to list make_four_vector "
        "normalize_four_vector double_mult_four_vector subtract_double subtract_four_vector values "
        "four_vector_ four_vector_max_value four_vector_min_value four_vector_mult_double "
        "add_double_to_four_vector_arr add_four_vector_arr assign_arr assign_metric assign_metric_real "
        "assign_metric_arr_real assign_metric_arr_real_same assign_metric_arr_same assign_metric_arr "
        "copy_four_vector_arr delete_four_vector_arr dot_four_vector_arr dot_four_vector_arr_single "
        "dot_four_vector_single_arr equal_double_arr is_equal_to_arr list_arr make_four_vector_arr "
        "normalize_four_vector_arr double_mult_four_vector_arr size_four_vector subtract_double_arr "
        "subtract_four_vector_arr subtract_four_vector_single_arr subtract_four_vector_arr_single "
        "values_arr four_vector_mult_double_arr add_real_to_four_vector assign_real dot_four_vector_real "
        "equal_real make_four_vector_real normalize_four_vector_real real_mult_four_vector subtract_real "
        "values_real four_vector_real_ four_vector_max_value_real four_vector_min_value_real "
        "four_vector_mult_real add_real_to_four_vector_arr assign_arr_real dot_four_vector_arr_real "
        "equal_real_arr make_four_vector_arr_real normalize_four_vector_arr_real real_mult_four_vector_arr "
        "subtract_real_arr values_arr_real four_vector_mult_real_arr",
        "crates/grtrans-core/tests/four_vector_operations.rs"
    )],
    "radtrans_integrate.f90": [
        ("init_radtrans_integrate_data integrate radtrans_integrate_lsoda radtrans_aux "
         "radtrans_lsoda_calc_rhs radtrans_lsoda_calc_rhs_npol radtrans_lsoda_calc_rhs_sph "
         "radtrans_lsoda_calc_jac radtrans_lsoda_calc_jac_npol radtrans_lsoda_calc_jac_sph "
         "radtrans_integrate_delo radtrans_integrate_formal radtrans_integrate_quadrature "
         "del_radtrans_integrate_data", "tests/python/test_transfer_session.py"),
        ("radtrans_rhs_form radtrans_rhs_form_npol radtrans_rhs_form_sph radtrans_jac_form "
         "radtrans_jac_form_npol radtrans_jac_form_sph radtrans_jac_form_sph_old calc_o "
         "imatrix_4_single opacity_matrix invert_delo_matrix_thin_single calc_delo_p_thin_single "
         "calc_delo_q_thin_single invert_delo_matrix_single calc_delo_p_single calc_delo_q_single",
         "tests/python/test_transfer_operators.py"),
    ],
    "opkdmain.f": [(name, f"crates/grtrans-transfer/tests/{test}.rs") for name, test in (
        ("dlsoda", "odepack_session"), ("dlsode","dlsode"), ("dlsodar","dlsodar"),
        ("dlsodes","dlsodes"), ("dlsodpk","dlsodpk"), ("dlsodkr","dlsodkr"),
        ("dlsodi","dlsodi"), ("dlsoibt","dlsoibt"), ("dlsodis","dlsodis"))],
    "calcgmin.f90": [("calc_gmin_subroutine","tests/python/test_electron_modules.py")],
    "calc_maxjutt.f90": [("calc_maxjutt_subroutine","tests/python/test_electron_modules.py")],
    "calc_maxcomp.f90": [("calc_maxcomp_subroutine","tests/python/test_electron_modules.py")],
    "fluid_model_sariaf.f90": [("init_sariaf sariaf_vals del_sariaf","tests/python/test_electron_modules.py")],
    "polsynchemis.f90": [
        ("polsynchpl%get_polsynchpl_facs synchpl%get_synchpl_facs polsynchth%shffunc polsynchth%jffunc "
         "polsynchth%shgmfunc polsynchth%iqx polsynchth%ivx polsynchth%iix sympolemisth%shffunc "
         "sympolemisth%jffunc sympolemisth%shgmfunc synchemis%ipx synchbinemis%fx synchbinemis%k53x",
         "crates/grtrans-physics/tests/synchrotron_fits.rs"),
        ("gxnum gpnum gvnum ganum gapnum gavnum find_inds_gxp interp_gxp del_polsynchpl "
         "initialize_polsynchpl polsynchpl synchpl polsynchth synchemis synchemisnoabs "
         "sympolemisth bnu synchbinemis","tests/python/test_polsynchemis.py"),
    ],
    "geodesics.f90": [
        ("load_geodesic interp_geo_point get_geo_tabs", "crates/grtrans-geodesics/tests/tabulated_ray.rs"),
        ("initialize_pixels initialize_geo_tabs construct_geodesic initialize_geokerr_args initialize_geodesic "
         "geokerr_wrapper del_geodesic del_geokerr_args", "crates/grtrans/tests/geodesic_camera.rs"),
    ],
    "emis.f90": [
        ("interpemis brememisheroic emis_model_bins", "crates/grtrans-physics/tests/emission_tables.rs"),
        ("calc_emissivity polsynchemis_wrapper lambda", "crates/grtrans-physics/tests/emis_dispatch.rs"),
        ("brememisgray select_emissivity_values", "crates/grtrans-physics/tests/emis_historical.rs"),
        ("rotate_emis invariant_emis invariant_intensity calc_opt_depth", "crates/grtrans/tests/emis_frames.rs"),
    ],
    "emis_old.f90": [("interpemis_noabs", "crates/grtrans-physics/tests/emission_tables.rs"),
                     ("interpemis polsynchemis_wrapper lambda select_emissivity_values calc_emissivity rotate_emis invariant_emis "
                      "invariant_intensity calc_opt_depth emis_model_synchth","crates/grtrans-physics/tests/emis_historical.rs")],
}

# The readback program prints every field from each of the fourteen original readers.
for model in ("thindisk", "numdisk", "phatdisk", "hotspot", "schnittman_hotspot", "harm",
              "harm3d", "harmpi", "iharm", "koral", "koral3d", "mb09", "thickdisk", "ffjet"):
    module = "hotspot_schnittman" if model == "schnittman_hotspot" else model
    DIRECT_CHECKS.setdefault(f"fluid_model_{module}.f90", []).append(
        (f"read_{model}_inputs", "crates/grtrans/tests/model_inputs.rs")
    )
for model in ("iharm", "mb09", "thickdisk"):
    DIRECT_CHECKS[f"fluid_model_{model}.f90"].append((f"advance_{model}_timestep", "tests/python/test_snapshot_cadence.py"))

for filename in ("emis.f90", "emis_old.f90"):
    DIRECT_CHECKS[filename].append(("initialize_emissivity del_emissivity", "crates/grtrans-physics/tests/emis_storage.rs"))
    DIRECT_CHECKS[filename].append(("emis_model emis_model_interp emis_model_lambda", "crates/grtrans-physics/tests/emis_model_setup.rs"))
    DIRECT_CHECKS[filename].append(("initialize_emis_params del_emis_params", "crates/grtrans-physics/tests/emis_params.rs"))
    DIRECT_CHECKS[filename].append(("assign_emis_params", "crates/grtrans-physics/tests/emis_plasma.rs"))
    DIRECT_CHECKS[filename].append(("emis_model_synchpl", "crates/grtrans-physics/tests/powerlaw_parameters.rs"))
DIRECT_CHECKS["emis.f90"].append(("emis_model_synchth", "crates/grtrans-physics/tests/emis_model_setup.rs"))
DIRECT_CHECKS["fluid.f90"].append(("get_hotspot_fluidvars get_schnittman_hotspot_fluidvars", "crates/grtrans-physics/tests/hotspot_fluid.rs"))
DIRECT_CHECKS["fluid.f90"].append((
    "convert_fluidvars_ffjet convert_fluidvars_thindisk convert_fluidvars_numdisk convert_fluidvars_sphacc "
    "convert_fluidvars_sariaf convert_fluidvars_hotspot convert_fluidvars_schnittman_hotspot "
    "convert_fluidvars_toy convert_fluidvars_powerlaw", "crates/grtrans-physics/tests/analytic_conversions.rs",
))
DIRECT_CHECKS["fluid_model_ffjet.f90"].append(("init_ffjet_data del_ffjet_data initialize_ffjet_model ffjet_vals", "crates/grtrans-physics/tests/ffjet_profiles.rs"))
DIRECT_CHECKS["fluid_model_phatdisk.f90"].append(("init_phatdisk phatdisk_vals del_phatdisk", "crates/grtrans-physics/tests/phatdisk_profiles.rs"))
DIRECT_CHECKS["fluid_model_thindisk.f90"].append(("init_thindisk thindisk_vals", "crates/grtrans-physics/tests/phatdisk_profiles.rs"))
DIRECT_CHECKS["fluid_model_numdisk.f90"].append(("initialize_numdisk_model numdisk_vals init_numdisk_data del_numdisk_data", "crates/grtrans-physics/tests/numdisk_table.rs"))
for module in ("fluid_model_mb09.f90", "fluid_model_thickdisk.f90"):
    DIRECT_CHECKS[module].append(("read_mb09_grid_file", "crates/grtrans-physics/tests/mckinney_grid.rs"))
DIRECT_CHECKS["fluid_model_mb09.f90"].append((
    "mb09_vals initialize_mb09_model load_mb09_data update_mb09_data init_mb09_data del_mb09_data",
    "crates/grtrans-physics/tests/grmhd_window.rs",
))
DIRECT_CHECKS["fluid_model_mb09.f90"].append((
    "calcrmks calcrmks_single calcthmks calcthmks_single calcthmks8 calcthmks8_single "
    "calcthmks6 calcthmks6_single calcthmks6_8 calcthmks6_8single "
    "findx1mks findx2mks6 findx2mks transformbl2mks umks2uks", "crates/grtrans-physics/tests/mb09_coordinates.rs",
))
DIRECT_CHECKS["fluid_model_mb09.f90"].append(("read_mb09_data", "crates/grtrans-physics/tests/mb09_snapshot.rs"))
DIRECT_CHECKS["fluid_model_mb09.f90"].append(("calc_mb09_jet_power", "tests/python/test_mb09.py"))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append((
    "thickdisk_vals initialize_thickdisk_model load_thickdisk_data update_thickdisk_data init_thickdisk_data del_thickdisk_data",
    "crates/grtrans-physics/tests/grmhd_window.rs",
))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append((
    "coord_def calcrmks calcrmks_single calcthmks6 calcthmks6_single calcthmks6_8 calcthmks6_8single "
    "findx1mks findx2mks6 findx2mks transformbl2mks umks2uks",
    "crates/grtrans-physics/tests/thickdisk_coordinates.rs",
))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append(("read_thickdisk_fieldline_file", "crates/grtrans-physics/tests/thickdisk_fieldline.rs"))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append(("read_thickdisk_grid_file", "crates/grtrans-physics/tests/thickdisk_grid_readback.rs"))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append(("read_thickdisk_data_header", "crates/grtrans-physics/tests/thickdisk_header.rs"))
DIRECT_CHECKS["fluid_model_thickdisk.f90"].append((
    "calc_thickdisk_mdot calc_thickdisk_jet_power calc_thickdisk_shellavg_properties",
    "tests/python/test_thickdisk.py",
))


for model in ("powerlaw", "toy", "sphacc"):
    DIRECT_CHECKS[f"fluid_model_{model}.f90"].append((f"del_{model}", "crates/grtrans-physics/tests/analytic_fluid_dispatch.rs"))


for module in ("emis.f90", "emis_old.f90"):
    DIRECT_CHECKS[module].append(("bbemis fbbemis fbbpolemis rhoemis", "crates/grtrans-physics/tests/blackbody_coefficients.rs"))
DIRECT_CHECKS["emis.f90"].append(("interpemis_noabs", "crates/grtrans-physics/tests/interp_fixture.rs"))


# Both FITS modules define the same twelve typed pixel overloads, four file
# operations and one integer keyword writer. The active module adds three wrappers.
fits_procedures = (
    "create_fits open_fits close_fits delete_fits write_fits_extra_keyword_int "
    "write_fits_array_int write_fits_image_int read_fits_array_int read_fits_image_int "
    "write_fits_array_real write_fits_image_real read_fits_array_real read_fits_image_real "
    "write_fits_array_dp write_fits_image_dp read_fits_array_dp read_fits_image_dp"
)
for module, extras in (("fits.f90", " aftpkyj aftpkyd aftpkys"), ("fits_prealwin_07102014.f90", "")):
    DIRECT_CHECKS[module] = [(fits_procedures + extras, "crates/grtrans-io/tests/fits_images.rs")]


# Entire routines for which the pinned source specifies no return value.
# Partially defined routines stay in the reference-test inventory with their limits.
UNDEFINED_RESULTS = {
    "fluid_model_iharm.f90": {
        "findx2iharm": ("The scalar overload never assigns its result. "
                        "The array overload and the active MKS/MMKS residuals have individual tests."),
    },
}


# Match definitions in both fixed- and free-form GRTRANS sources. Interface
# declarations describe callees. Nested procedures have a distinct qualified name.
PROCEDURE = re.compile(
    r"^(?:(?:recursive|pure|elemental|real|integer|logical|complex|double\s+precision)"
    r"(?:\([^)]*\)|\*\d+)?\s+)*(subroutine|function|program)\s+(\w+)", re.I
)


def definitions(path: str, source: str):
    scope = []
    interface = 0
    for number, line in enumerate(source.splitlines(), 1):
        if Path(path).suffix.lower() in {".f", ".for", ".f77"} and line[:1].lower() in {"c", "*", "!"}:
            continue
        # String literals can contain exclamation marks, semicolons and keywords.
        line = re.sub('\'(?:\'\'|[^\'])*\'|"(?:""|[^"])*"', "''", line)
        for part in line.split("!", 1)[0].lower().split(";"):
            statement = part.strip()
            if re.match(r"^(?:abstract\s+)?interface\b", statement):
                interface += 1
            elif re.match(r"^end\s*interface\b", statement):
                interface -= 1
            elif not interface:
                found = PROCEDURE.match(statement)
                if found:
                    scope.append(found[2])
                    yield "%".join(scope), number
                elif scope and re.fullmatch(r"end(?:\s*(?:function|subroutine|program)(?:\s+\w+)?)?", statement):
                    scope.pop()


def procedure_inventory(sources: dict[str, str], commit: str) -> tuple[list[str], str]:
    root = Path(__file__).resolve().parents[1]
    routines = {name: list(definitions(name, content)) for name, content in sorted(sources.items())
                if Path(name).suffix.lower() in FORTRAN_SUFFIXES}
    count = sum(map(len, routines.values()))
    lines = ["", "## Fortran procedure inventory", "",
             f"The source contains {count} procedure and program definitions in {len(routines)} Fortran files. "
             "Interface declarations are excluded. Names containing `%` identify internal procedures. "
             "Each link points to the definition at the pinned revision.", "",
             "Each file lists the reference checks reviewed so far. "
             "An entry under further review may already run through a camera or module regression. "
             "Individual tests cover the cases described in the linked test and porting matrix.", ""]
    reconciled = 0
    undefined_count = 0
    categories = {file: label for label, files in CATEGORIES for file in files}
    coverage = {label: [0, 0, 0] for label, _ in CATEGORIES}
    pending_files = {}

    def pending_anchor(area):
        return re.sub(r"[^a-z0-9]+", "-", area.lower()).strip("-") + "-awaiting-checks"
    for source, procedures in routines.items():
        index = dict(procedures)
        if len(index) != len(procedures):
            raise ValueError(f"ambiguous procedure names in {source}")
        checked = set()
        lines.extend([f"<details><summary>{source} ({len(index)} definitions)</summary>", ""])
        prefix = f"https://github.com/jadexter/grtrans/blob/{commit}/{source}"
        def link(name):
            return f"[`{name}`]({prefix}#L{index[name]})" if commit else f"`{name}`"
        for names, test in DIRECT_CHECKS.get(source, []):
            if not (root / test).is_file():
                raise ValueError(f"missing reference test {test}")
            members = names.split()
            if not set(members) <= index.keys() or checked.intersection(members):
                raise ValueError(f"invalid direct-comparison mapping in {source}: {names}")
            lines.extend([f"Compared by [{Path(test).name}](../{test})", "",
                          ", ".join(map(link, members)), ""])
            checked.update(members)
        reconciled += len(checked)
        area = categories.get(source, "Other Fortran sources")
        undefined = UNDEFINED_RESULTS.get(source, {})
        if not undefined.keys() <= index.keys() or checked.intersection(undefined):
            raise ValueError(f"invalid undefined-result mapping in {source}")
        for name, reason in undefined.items():
            # These specific functions consist only of REAL declarations and comments.
            # A new executable statement, including a call or branch, needs review.
            for line in sources[source].splitlines()[index[name]:]:
                statement = line.partition("!")[0].strip().lower()
                if statement.startswith("end function"):
                    break
                if statement and not re.fullmatch(r"real\(kind=8\)\s*,?[^=]*::[a-z0-9_ ,]+", statement):
                    raise ValueError(f"review undefined-result classification for {source}:{name}")
            else:
                raise ValueError(f"missing end of {source}:{name}")
            lines.extend([f"Upstream result undefined for {link(name)}. {reason}", ""])
        undefined_count += len(undefined)
        totals = coverage.setdefault(area, [0, 0, 0])
        totals[0] += len(procedures)
        totals[1] += len(checked)
        totals[2] += len(undefined)
        remaining = [n for n in index if n not in checked and n not in undefined]
        if remaining:
            pending_files.setdefault(area, []).append(
                f"| `{source}` | {len(remaining)} | {', '.join(map(link, remaining))} |"
            )
            label = "definition" if len(remaining) == 1 else "definitions"
            lines.extend([f"[{len(remaining)} {label} awaiting individual checks](#{pending_anchor(area)})", ""])
        elif not index:
            includes = re.findall(r"""^\s*include\s+['"]([^'"]+)['"]""", sources[source], re.I | re.M)
            lines.extend(["Build unit including " + ", ".join(f"`{v}`" for v in includes) + ".", ""])
        lines.extend(["</details>", ""])
    if missing := (DIRECT_CHECKS.keys() | UNDEFINED_RESULTS.keys()) - routines.keys():
        raise ValueError(f"sources missing from checkout: {sorted(missing)}")
    lines.extend([f"The inventory links individual reference checks for {reconciled} of {count} definitions. "
                  "The README lists scientific feature coverage.", ""])
    lines.extend(["## Definitions awaiting individual checks", "",
                  "A camera comparison can exercise several of these routines together. "
                  "This list tracks which routines still need their own comparison with the original. "
                  "Each name opens its definition in the pinned Fortran source.", ""])
    if not pending_files:
        lines.extend(["Every definition with a defined upstream result has an individual reference check.", ""])
    for area in coverage:
        if area in pending_files:
            lines.extend([f"### {area} awaiting checks", "",
                          "| Source file | Still to check | Original routines |", "| --- | ---: | --- |",
                          *pending_files[area], ""])
    summary = (f"The source audit covers {count} definitions in {len(routines)} Fortran files. "
               f"{reconciled} have individual reference checks linked in the inventory. "
               f"{undefined_count} {'has' if undefined_count == 1 else 'have'} no defined upstream result. "
               f"{count-reconciled-undefined_count} still need individual checks.")
    table = ["| Source area | Definitions | Individually checked | Upstream result undefined | Still to check |",
             "| --- | ---: | ---: | ---: | ---: |"]
    for area, (total, covered, undefined) in coverage.items():
        if total:
            pending = total - covered - undefined
            detail = f"[{pending}](docs/SOURCE_INVENTORY.md#{pending_anchor(area)})" if pending else "0"
            table.append(f"| {area} | {total} | {covered} | {undefined} | {detail} |")
    return lines, summary + "\n\n" + "\n".join(table)


def readme_with_summary(content: str, summary: str) -> str:
    begin, end = "<!-- fortran-inventory:start -->", "<!-- fortran-inventory:end -->"
    if content.count(begin) != 1 or content.count(end) != 1 or content.index(begin) >= content.index(end):
        raise ValueError("README needs one ordered pair of Fortran inventory markers")
    return content.split(begin)[0] + begin + "\n" + summary + "\n" + end + content.split(end)[1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True)
    ap.add_argument("--out", default="docs/SOURCE_INVENTORY.md")
    ap.add_argument("--readme", type=Path, help="also update or check the marked audit summary in this README")
    ap.add_argument("--check", action="store_true", help="fail if the saved inventory differs; leave it untouched")
    args = ap.parse_args()
    up = Path(args.upstream)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=up,
                            capture_output=True, text=True).stdout.strip()

    sources = read_sources(up, commit)
    lines = []
    lines.append("# GRTRANS source inventory\n")
    lines.append(f"Generated by `scripts/inventory.py` from upstream revision\n`{commit}`. "
                 "Line counts and definitions come from the source files at that revision.\n")
    seen = set()
    total = 0
    for cat, files in CATEGORIES:
        lines.append(f"\n## {cat}\n")
        lines.append("| File | Lang | LOC | Responsibility | Methods / assumptions | Rust target | Deps |")
        lines.append("| --- | --- | --- | --- | --- | --- | --- |")
        for fn in files:
            loc = len(sources[fn].splitlines())
            total += loc
            seen.add(fn)
            lang = "F90" if fn.endswith(".f90") else ("F77" if fn.endswith(".f") else "Py")
            resp, meth, target, deps = META.get(fn, ("?", "?", "?", "?"))
            lines.append(f"| `{fn}` | {lang} | {loc} | {resp} | {meth} | {target} | {deps} |")
    # any source files not categorized
    unknown = sorted(sources.keys() - seen)
    if unknown:
        lines.append("\n## Uncategorized files\n")
        for fn in unknown:
            loc = len(sources[fn].splitlines())
            total += loc
            lines.append(f"- `{fn}` ({loc} lines)")
    lines.append(f"\n**Total source lines (categorized Files): {total}**\n")
    procedure_lines, summary = procedure_inventory(sources, commit)
    lines.extend(procedure_lines)
    out = Path(args.out)
    generated = "\n".join(lines) + "\n"
    documents = {out: generated}
    if args.readme:
        documents[args.readme] = readme_with_summary(args.readme.read_text(encoding="utf-8"), summary)
    for path, content in documents.items():
        if args.check:
            if not path.is_file() or path.read_bytes() != content.encode("utf-8"):
                print(f"{path} is missing or stale. Run the inventory command without --check.", file=sys.stderr)
                return 1
            print(f"{path} matches upstream {commit or up}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content, encoding="utf-8")
            print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
