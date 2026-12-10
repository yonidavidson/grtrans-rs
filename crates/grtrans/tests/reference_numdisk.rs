//! All pixels from the original GRTRANS 136 x 136 disk temperature table.
use grtrans::{inputs::read_inputs, run::try_run};
use std::path::Path;

#[test]
fn reads_the_distributed_table_at_two_inclinations_and_three_frequencies() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures/numdisk");
    let mut input = read_inputs(&dir.join("inputs.in"));
    input.fdfile = dir.join(&input.fdfile).to_str().unwrap().to_owned();
    let images = try_run(&input).unwrap();
    assert_eq!(images.len(), 6);
    let mut pixels = include_str!("../../../reference/fixtures/numdisk/stokes.txt").lines();
    for (frame, image) in images.iter().enumerate() {
        assert_eq!((image.nx, image.ny, image.nvals), (6, 6, 4));
        let mut error = [0.; 4];
        let mut scale = [0.; 4];
        let (stokes, tail) = image.ivals.as_chunks::<4>();
        assert!(tail.is_empty());
        for actual in stokes {
            let expected: Vec<f64> = pixels
                .next()
                .unwrap()
                .split_whitespace()
                .map(|token| token.parse().unwrap())
                .collect();
            assert_eq!(expected.len(), 4);
            for k in 0..4 {
                error[k] += (f64::from(actual[k]) - expected[k]).abs();
                scale[k] += expected[k].abs();
            }
        }
        for k in 0..4 {
            assert!(
                error[k] <= 2e-6 * scale[k],
                "image {frame} Stokes {k}: {} / {}",
                error[k],
                scale[k]
            );
        }
    }
    assert!(pixels.next().is_none());
}
