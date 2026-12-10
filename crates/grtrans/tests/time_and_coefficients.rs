//! Small-camera regressions against the upstream c76cb11 executable.
//! Start from each named reference deck and apply the overrides below.
use grtrans::{inputs, run};
use std::path::Path;

fn deck(case: &str) -> inputs::Inputs {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../reference/fixtures")
        .join(case);
    let mut inp = inputs::read_inputs(&dir.join("inputs.in"));
    inp.fdfile = dir.join(&inp.fdfile).to_string_lossy().into_owned();
    inp.iname = "delo".into();
    inp.nn = [6, 6, 200];
    inp.i2 = 36;
    inp
}

fn check_sum(image: &run::Image, component: usize, expected: f64) {
    let sum: f64 = image
        .ivals
        .chunks_exact(image.nvals)
        .map(|pixel| f64::from(pixel[component]))
        .sum();
    assert!(
        (sum - expected).abs() < 1e-5 * expected.abs(),
        "{sum} vs {expected}"
    );
}

#[test]
fn ffjet_coefficient_selection() {
    let mut inp = deck("ffjet");
    // Stokes V distinguishes retaining all coefficients from disabling Faraday terms.
    for (flags, i, v) in [
        ([1; 7], 2.5627896765e-4, 7.8831073258e-7),
        ([1, 1, 1, 1, 0, 0, 0], 2.5627896765e-4, 7.2948578915e-7),
        ([0; 7], 2.5658416877e-4, 7.3056746591e-7),
    ] {
        inp.coefindx = flags;
        let images = run::try_run(&inp).unwrap();
        assert_eq!(images.len(), 1);
        check_sum(&images[0], 0, i);
        check_sum(&images[0], 3, v);
    }
}

#[test]
fn moving_hotspots_match_each_fortran_frame() {
    for (case, nload, sums) in [
        (
            "hotspot",
            1,
            [1.05495869e-9, 2.86274097e-11, 2.29120927e-11],
        ),
        (
            "hotspot",
            2,
            [2.95808299e-9, 2.51180101e-10, 5.24754639e-12],
        ),
        (
            "schnittman",
            1,
            [3.4033394741e13, 3.9071655653e13, 4.1188829814e13],
        ),
        (
            "schnittman",
            2,
            [3.5763031446e13, 3.4394240370e13, 4.0472735734e13],
        ),
    ] {
        let mut inp = deck(case);
        inp.nt = 3;
        inp.nload = nload;
        if case == "schnittman" {
            // RHO uses the density assigned by the upstream Schnittman model.
            inp.ename = "RHO".into();
            inp.nvals = 1;
        }
        let images = run::try_run(&inp).unwrap();
        assert_eq!(images.len(), sums.len());
        for (img, expected) in images.iter().zip(sums) {
            check_sum(img, 0, expected);
        }
    }
}

#[test]
fn partial_camera_uses_zero_for_untraced_arrival_times() {
    // Fortran reads unassigned t0 entries outside i1:i2 during normalization.
    // Upstream with zero-filled allocations gives the following Stokes I sums.
    let mut inp = deck("schnittman");
    inp.i1 = 5;
    inp.nt = 2;
    inp.nload = 2;
    inp.ename = "RHO".into();
    inp.nvals = 1;
    let images = run::try_run(&inp).unwrap();
    assert_eq!(images.len(), 2);
    for (image, expected) in images.iter().zip([3.57405223e13, 3.44128810e13]) {
        assert_eq!(image.ivals[..4], [0.0; 4]);
        check_sum(image, 0, expected);
    }
}

#[test]
fn electron_tail_stokes_match_fortran() {
    let mut inp = deck("sariaf");
    inp.ename = "POLSYNCHPL".into();
    inp.stype = "tail".into();
    inp.nvals = 4;
    // p1 stays at 3.5 in the deck. p2 controls the tail fit only.
    // For the final row, compile upstream calcgmin.f90 with -finit-local-zero.
    for (p2, gmax, sums) in [
        (
            3.0,
            100.0,
            [
                0.0085864087054688,
                -0.0009244881525774,
                0.0007284513265802,
                -0.0002956018629661,
            ],
        ),
        (
            3.0,
            1e5,
            [
                0.0098433416451371,
                -0.0010004219691382,
                0.0007482220125894,
                -0.0003017860214398,
            ],
        ),
        (
            3.5,
            1e5,
            [
                0.010171211693887,
                -0.0012265861428205,
                0.0008011041267082,
                -0.0002515378440933,
            ],
        ),
    ] {
        inp.p2 = p2;
        inp.gmax = gmax;
        let images = run::try_run(&inp).unwrap();
        for (component, sum) in sums.into_iter().enumerate() {
            check_sum(&images[0], component, sum);
        }
    }
}
