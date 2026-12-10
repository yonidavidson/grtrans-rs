use grtrans_core::four_vector::{FourVector, Metric};
use grtrans_physics::models::harm::{grid_coordinates, grid_vector_to_ks, polar_residual};

#[test]
fn maps_2d_harm_coordinates_and_vectors_like_fortran() {
    let mut maxima = [0_f64; 3];
    let mut cases = 0;
    for line in include_str!("../../../reference/fixtures/fortran/harm_coordinates.txt").lines() {
        let mut fields = line.split_whitespace().map(|v| v.parse::<f64>().unwrap());
        let [h, r, theta, probe, expected, x1, x2] =
            std::array::from_fn(|_| fields.next().unwrap());
        let vector = FourVector::new(
            std::array::from_fn(|_| fields.next().unwrap()),
            Metric::new(std::array::from_fn(|_| fields.next().unwrap())),
        );
        let grid = grid_coordinates(r as f32, theta as f32, h as f32);
        maxima[0] = maxima[0].max((polar_residual(probe, theta, h) - expected).abs());
        for (actual, want) in grid.into_iter().zip([x1, x2]) {
            maxima[1] = maxima[1].max((f64::from(actual) - want).abs());
        }
        for slope in [Some(h as f32), None] {
            // Isolate the vector transform with x2 from the native readback.
            let actual = grid_vector_to_ks(vector, r as f32, x2 as f32, slope);
            assert_eq!(actual.metric, vector.metric);
            for component in actual.data {
                maxima[2] = maxima[2].max((component - fields.next().unwrap()).abs());
            }
        }
        assert!(fields.next().is_none());
        cases += 1;
    }
    eprintln!("maximum residual, grid and vector differences: {maxima:?}");
    assert_eq!(cases, 45);
    assert!(maxima[0] < 1e-15 && maxima[1] < 2e-6 && maxima[2] < 2e-6);
}

#[test]
fn f32_south_pole_has_its_boundary_coordinate() {
    for h in [0., 0.3, 1., 1.75] {
        assert_eq!(grid_coordinates(1., std::f32::consts::PI, h), [0., 1.]);
    }
}
