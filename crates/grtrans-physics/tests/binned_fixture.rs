use grtrans_physics::binned::GammaBins;

#[test]
fn binned_synchrotron_matches_fortran() {
    let bins = GammaBins::new(2.0, 4096.0, 4).unwrap();
    let fixture = include_str!("../../../reference/fixtures/fortran/test_binned.txt");
    let mut max_error = 0.0_f64;
    for line in fixture.lines() {
        let row: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let (j, alpha) = bins.coefficients(row[0], row[1], row[2], &row[3..7]);
        for (computed, expected) in [(j, row[7]), (alpha, row[8])] {
            if expected == 0.0 {
                assert_eq!(computed, 0.0);
            } else {
                let error = (computed / expected - 1.0).abs();
                assert!(error < 1e-12, "{computed} vs {expected}, error {error}");
                max_error = max_error.max(error);
            }
        }
    }
    println!("largest relative coefficient difference {max_error:e}");
}
