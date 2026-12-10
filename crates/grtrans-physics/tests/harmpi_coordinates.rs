use grtrans_core::four_vector::{FourVector, Metric};
use grtrans_physics::models::harmpi::coordinates::{
    grid_coordinates, grid_vector_to_ks, polar_residual,
};

#[test]
fn mks_coordinates_match_scalar_and_array_fortran_calls() {
    let mut maxima = [0_f64; 3];
    let mut count = 0;
    for line in include_str!("../../../reference/fixtures/fortran/harmpi_coordinates.txt").lines() {
        let mut fields = line.split_whitespace().map(|v| v.parse::<f64>().unwrap());
        let [slope, row_slope, r, theta, phi, x, scalar, batch] =
            std::array::from_fn(|_| fields.next().unwrap());
        let expected = std::array::from_fn::<_, 3, _>(|_| fields.next().unwrap());
        for (h, want) in [(row_slope, scalar), (slope, batch)] {
            maxima[0] = maxima[0].max((polar_residual(x, theta, h) - want).abs());
        }
        let actual = grid_coordinates(r as f32, theta as f32, phi as f32, slope);
        for (got, want) in actual.into_iter().zip(expected) {
            maxima[1] = maxima[1].max((f64::from(got) - want).abs());
        }
        let vector = FourVector::new(
            std::array::from_fn(|_| fields.next().unwrap()),
            Metric::new(std::array::from_fn(|_| fields.next().unwrap())),
        );
        let transformed = grid_vector_to_ks(vector, r as f32, expected[1] as f32, slope);
        assert_eq!(transformed.metric, vector.metric);
        for got in transformed.data {
            maxima[2] = maxima[2].max((got - fields.next().unwrap()).abs());
        }
        assert!(fields.next().is_none());
        count += 1;
    }
    eprintln!("maximum absolute residual, coordinate and vector differences {maxima:?}");
    assert_eq!(count, 50);
    assert!(maxima[0] < 1e-15 && maxima[1] < 2e-6 && maxima[2] < 2e-6);
    assert_eq!(
        grid_coordinates(1., std::f32::consts::PI, -2., 0.3),
        [0., 1., -2.]
    );
}
