//! Upstream fluid_model::assign_source_params, evaluated before emissivity.
use grtrans_physics::SourceParams;

#[test]
fn thermal_tail_matches_fortran() {
    let fixture = include_str!("../../../reference/fixtures/fortran/test_electron_tail.txt");
    for row in fixture.lines() {
        let values: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let [p2, muval, gmax, jetalphaval, density, temp, expected_gmin, expected_nth] = values[..]
        else {
            panic!("invalid electron-tail fixture row")
        };
        let source = SourceParams {
            p2,
            muval,
            gmax,
            jetalphaval,
            ..Default::default()
        };
        let mut nth = [-1.0];
        let gmin = source.assign_tail(&[density], &[temp], &mut nth);
        for (actual, expected) in [(gmin[0], expected_gmin), (nth[0], expected_nth)] {
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs(),
                "{row}: {actual}"
            );
        }
    }
}
