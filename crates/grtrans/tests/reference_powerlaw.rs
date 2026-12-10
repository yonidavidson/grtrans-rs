//! End-to-end reference test: POWERLAW (power-law jet with toroidal field).
//!
//! Reproduces the upstream regression case
//! (run_grtrans_test_problems_public.py) from reference/fixtures/powerlaw.
//! Upstream tolerance: 2e-2 relative.

use grtrans::driver::{trace_ray, TraceOptions};
use grtrans_geodesics::rays::{initialize_geodesic, initialize_pixels};
use grtrans_physics::fluid::{load_fluid_model, FluidArgs, SourceParams};
use rayon::prelude::*;

fn fixture(path: &str) -> Vec<f64> {
    let full = format!(
        "{}/../../reference/fixtures/{path}",
        env!("CARGO_MANIFEST_DIR")
    );
    let bytes = std::fs::read(&full).unwrap_or_else(|_| panic!("missing fixture {full}"));
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .copied()
        .map(f64::from_le_bytes)
        .collect()
}

#[test]
fn powerlaw_matches_reference() {
    let spin = 0.0;
    let mu0 = 0.5;
    let nx = 200usize;
    let ny = 200usize;
    let nup = 1600usize;
    let nvals = 4usize;
    let nu0 = 3.45e11;

    let args = initialize_pixels(
        true,
        1,
        mu0,
        -0.5,
        spin,
        5e-5,
        1.0,
        4000.0, // rcut
        1,      // nrotype = 1 (circular grid)
        1200.0,
        4000.0,
        0.0,
        2.0 * std::f64::consts::PI,
        nx,
        ny,
        nup,
    );
    let fargs = FluidArgs {
        nscl: 1e5,
        tscl: 5e11,
        nnthscl: 8e4,
        nnthp: 2.9,
        beta: 10.0,
        np: 0.0,
        tp: 0.0,
        rin: 3200.0,
        rout: 3300.0,
        thin: -0.02,
        thout: 0.02,
        phiin: 0.0,
        phiout: 1e4,
        mbh: 4e6,
        ..Default::default()
    };
    let mut loaded = load_fluid_model("POWERLAW", spin, &fargs);

    let opts = TraceOptions {
        ename: "POLSYNCHTH".to_string(),
        iname: "lsoda".to_string(),
        nvals,
        freqs: vec![nu0],
        ..Default::default()
    };
    let sp = SourceParams {
        mbh: 4e6,
        mdot: 1.5e15,
        gminval: 1.0,
        muval: 0.25,
        ..Default::default()
    };

    let npix = nx * ny;
    let results: Vec<(usize, Vec<f64>)> = (0..npix)
        .into_par_iter()
        .map(|i| {
            let (ray, status) = initialize_geodesic(&args, i);
            let mut loaded_local = loaded.clone();
            let vals = trace_ray(&mut loaded_local, &ray, status, &sp, &opts, false);
            (i, vals)
        })
        .collect();
    let _ = &mut loaded;
    let mut ours = vec![0.0f64; npix * nvals];
    for (i, vals) in results {
        for q in 0..nvals {
            ours[i * nvals + q] = vals[q];
        }
    }

    let reference = fixture("powerlaw/ivals.f64.bin");
    // reference layout: [pixel][stokes][freq=1]
    assert_eq!(reference.len(), ours.len());
    let num: f64 = ours
        .iter()
        .zip(reference.iter())
        .map(|(a, b)| (a - b).abs())
        .sum();
    let den: f64 = reference.iter().map(|b| b.abs()).sum();
    let err = num / den;
    println!("POWERLAW relative error vs upstream reference: {err:e}");
    assert!(err < 2e-2, "POWERLAW relative error {err:e} exceeds 2e-2");
}

/// The original POWERLAW heating prescription uses density when computing
/// beta. A fixed proton/electron temperature ratio cannot distinguish it.
#[test]
fn varying_temperature_ratio_matches_the_native_polarized_camera() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference");
    let mut inputs = grtrans::inputs::read_inputs(&root.join("upstream/powerlaw_heating.in"));
    let reference = include_str!("../../../reference/fixtures/fortran/powerlaw_heating_camera.txt");
    let mut rows = reference.lines();
    for beta in [0.0001, 0.01, 1.0, 10.0] {
        for cutoff in [1.0, 8.0, 15.0] {
            inputs.fbeta = beta;
            inputs.gmin = cutoff;
            let header = rows.next().unwrap().split_whitespace().collect::<Vec<_>>();
            assert_eq!(header[2].parse::<f64>().unwrap(), beta);
            assert_eq!(header[4].parse::<f64>().unwrap(), cutoff);
            let errors = native_camera_errors(&inputs, &mut rows);
            let tolerance = if beta == 0.0001 && cutoff == 8. {
                1e-4
            } else {
                1e-3
            };
            for (s, err) in errors.into_iter().enumerate() {
                assert!(
                    err < tolerance,
                    "fbeta {beta}, gmin {cutoff}, Stokes {s}: {err:e}"
                );
            }
        }
    }
    assert!(rows.next().is_none());
}

fn native_camera_errors(
    inputs: &grtrans::inputs::Inputs,
    rows: &mut std::str::Lines<'_>,
) -> [f64; 4] {
    let images = grtrans::run::try_run(inputs).unwrap();
    assert_eq!(images.len(), 1);
    let image = &images[0];
    assert_eq!((image.nx, image.ny, image.nvals), (4, 4, 4));
    assert_eq!(image.ivals.len(), 64);
    let mut errors = [0.; 4];
    let mut scales = [0.; 4];
    for pixel in image.ivals.as_chunks::<4>().0 {
        let mut row = rows.next().unwrap().split_whitespace();
        for s in 0..4 {
            let expected = row.next().unwrap().parse::<f64>().unwrap();
            errors[s] += (f64::from(pixel[s]) - expected).abs();
            scales[s] += expected.abs();
        }
        assert!(row.next().is_none());
    }
    std::array::from_fn(|s| errors[s] / scales[s])
}

#[test]
fn powerlaw_parameters_reproduce_the_native_polarized_image() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference");
    let inputs = grtrans::inputs::read_inputs(&root.join("upstream/powerlaw_parameters.in"));
    let mut rows =
        include_str!("../../../reference/fixtures/fortran/powerlaw_parameter_camera.txt").lines();
    let errors = native_camera_errors(&inputs, &mut rows);
    assert!(rows.next().is_none());
    eprintln!("Native power-law parameter camera relative errors {errors:?}");
    assert!(errors.into_iter().all(|err| err < 1e-5));
}
