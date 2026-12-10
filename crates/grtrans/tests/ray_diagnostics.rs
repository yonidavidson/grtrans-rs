//! Each fixture row is one pixel from an upstream c76cb11 FITS extension,
//! in frequency-major order, using the reference deck and overrides below.
use grtrans::{inputs::read_inputs, run::try_run};
use std::path::Path;

#[test]
fn diagnostic_images_match_fortran() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures");
    for (case, steps, channels, fixture) in [
        (
            "thindisk",
            1,
            11,
            include_str!("../../../reference/fixtures/fortran/diagnostics_thindisk.txt"),
        ),
        (
            "sariaf",
            200,
            23,
            include_str!("../../../reference/fixtures/fortran/diagnostics_sariaf.txt"),
        ),
    ] {
        let mut inp = read_inputs(&root.join(case).join("inputs.in"));
        inp.extra = 1;
        inp.iname = "delo".into();
        inp.nvals = 4;
        let side = if case == "thindisk" {
            inp.nfreq = 2;
            inp.fmax = 4.82e16;
            inp.gridvals = [6., 10., 6., 10.];
            2
        } else {
            inp.gridvals = [5., 15., 5., 15.];
            3
        };
        inp.nn = [side, side, steps];
        inp.i2 = side * side;
        let images = try_run(&inp).unwrap();
        let rows: Vec<_> = fixture
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>()
            })
            .collect();
        assert_eq!(images.len() * (side * side) as usize, rows.len());
        let mut errors = vec![0.; channels];
        let mut scales = vec![0.; channels];
        for (frame, img) in images.iter().enumerate() {
            assert_eq!(img.nvals, channels);
            for (pixel, values) in img.ivals.chunks_exact(channels).enumerate() {
                let reference = &rows[frame * img.nx * img.ny + pixel];
                assert_eq!(reference.len(), channels);
                for q in 0..channels {
                    errors[q] += (f64::from(values[q]) - reference[q]).abs();
                    scales[q] += reference[q].abs();
                }
            }
        }
        for q in 0..channels {
            assert!(
                errors[q] <= 2e-6 * scales[q],
                "{case} channel {q}: {} / {}",
                errors[q],
                scales[q]
            );
        }
    }
}
