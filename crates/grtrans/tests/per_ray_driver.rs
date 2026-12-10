//! Camera placement, frequency/source loops and per-pixel transfer against grtrans_driver.
use grtrans::inputs::read_inputs;
use grtrans::run::try_run;
use std::path::Path;

#[test]
fn selected_pixels_match_the_original_per_ray_driver() {
    let mut input = read_inputs(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/upstream/powerlaw_heating.in"),
    );
    input.nfreq = 2;
    input.fmax = input.fmin * 1.7;
    input.extra = 1;
    let base_cutoff = input.gmin;
    let mut records =
        include_str!("../../../reference/fixtures/fortran/per_ray_driver.txt").lines();
    let mut worst = 0f64;
    for pixel in [2, 5, 11] {
        input.i1 = pixel;
        input.i2 = pixel;
        let offset = (pixel - 1) as usize;
        for source in 1..=2 {
            input.gmin = base_cutoff * f64::from(source);
            let images = try_run(&input).unwrap();
            assert_eq!(images.len(), 2);
            for (k, camera) in images.iter().enumerate() {
                let row: Vec<f64> = records
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect();
                assert_eq!(row[..3], [pixel as f64, f64::from(source), (k + 1) as f64]);
                assert_eq!(row[3..5], camera.ab[offset].map(f64::from));
                assert_eq!((camera.nx, camera.ny, camera.nvals), (4, 4, 23));
                assert_eq!(row.len(), 28);
                for (i, values) in camera.ivals.as_chunks::<23>().0.iter().enumerate() {
                    if i != offset {
                        assert!(values.iter().all(|&v| v == 0.));
                        continue;
                    }
                    for (channel, (&actual, &expected)) in values.iter().zip(&row[5..]).enumerate()
                    {
                        if expected == 0. {
                            assert_eq!(actual, 0.);
                        } else {
                            let err = ((f64::from(actual) - expected) / expected).abs();
                            worst = worst.max(err);
                            assert!(err<1e-4,"pixel {pixel}, source {source}, frequency {k}, channel {channel}: {actual:e} vs {expected:e}");
                        }
                    }
                }
            }
        }
    }
    assert!(records.next().is_none());
    println!("Maximum relative native-driver camera error {worst:e}");
}
