//! End-to-end reference test: HARM (GRMHD snapshot).
//!
//! Reproduces the upstream regression case
//! (run_grtrans_test_problems_public.py) from reference/fixtures/harm.
//! Upstream tolerance: 1e-2 relative.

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
fn harm_matches_reference() {
    let spin = 0.9375;
    let mu0 = 0.6428;
    let nx = 150usize;
    let ny = 150usize;
    let nup = 400usize;
    let nvals = 1usize;
    let nu0 = 2.3e11;

    let args = initialize_pixels(
        true, 1, mu0, -0.5, spin, 0.04, 1.0, 1.0, 2, -13.0, 13.0, -13.0, 13.0, nx, ny, nup,
    );
    let dump = format!(
        "{}/../../reference/fixtures/harm/dump",
        env!("CARGO_MANIFEST_DIR")
    );
    let fargs = FluidArgs {
        hfile: format!("{dump}040"),
        dfile: dump,
        indf: 40,
        nt: 1,
        mbh: 4e6,
        mdot: 1.57e15,
        ..Default::default()
    };
    let mut loaded = load_fluid_model("HARM", spin, &fargs);

    let opts = TraceOptions {
        ename: "POLSYNCHTH".to_string(),
        iname: "lsoda".to_string(),
        nvals,
        freqs: vec![nu0],
        ..Default::default()
    };
    let sp = SourceParams {
        mbh: 4e6,
        mdot: 1.57e15,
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

    let reference = fixture("harm/ivals.f64.bin");
    assert_eq!(reference.len(), ours.len());
    let num: f64 = ours
        .iter()
        .zip(reference.iter())
        .map(|(a, b)| (a - b).abs())
        .sum();
    let den: f64 = reference.iter().map(|b| b.abs()).sum();
    let err = num / den;
    println!("HARM relative error vs upstream reference: {err:e}");
    assert!(
        err < 1e-2,
        "HARM relative error {err:e} exceeds upstream 1e-2"
    );
}

#[test]
fn harm_camera_spin_matches_fortran() {
    use grtrans::{inputs::Inputs, run::load_input_fluid};
    let prefix = format!(
        "{}/../../reference/fixtures/harm/dump",
        env!("CARGO_MANIFEST_DIR")
    );
    for row in include_str!("../../../reference/fixtures/fortran/harm_camera_spin.txt").lines() {
        let mut fields = row.split_whitespace();
        let spin = fields.next().unwrap().parse().unwrap();
        let accepted = fields.next() == Some("1");
        for nt in [1, 2] {
            // Exercise a single dump using its own header and a rolling camera
            // window with an explicitly supplied grid and one resident snapshot.
            let input = Inputs {
                fname: "HARM".into(),
                fdfile: prefix.clone(),
                fhfile: if nt == 1 {
                    String::new()
                } else {
                    format!("{prefix}040")
                },
                findf: 40,
                fnt: 1,
                nt,
                spin,
                ..Inputs::default()
            };
            match load_input_fluid(&input) {
                Ok(_) => assert!(accepted, "spin {spin:.17} nt {nt}"),
                Err(message) => {
                    assert!(!accepted, "{message}");
                    assert!(message.contains("HARM header spin"), "{message}");
                }
            }
        }
    }
}
