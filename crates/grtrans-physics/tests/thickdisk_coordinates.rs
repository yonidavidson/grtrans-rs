use grtrans_physics::models::thickdisk::coordinates::{
    coord_def, grid_coordinates, grid_vector_to_ks, legacy_polar_residual, polar_residual,
    radial_residual, radius, theta, theta_f32,
};

#[test]
fn thickdisk_coordinates_match_native_scalar_and_array_routines() {
    let mut maxima = [0_f64; 5];
    let mut count = 0;
    for line in
        include_str!("../../../reference/fixtures/fortran/thickdisk_coordinates.txt").lines()
    {
        let mut values = line.split_whitespace().map(|v| v.parse::<f64>().unwrap());
        let [xbr, x, y, r, source_r, th, ph] = std::array::from_fn(|_| values.next().unwrap());
        coord_def();
        let mut compare = |k: usize, actual: f64, expected: f64| {
            assert!(actual.is_finite() && expected.is_finite());
            maxima[k] = maxima[k].max((actual - expected).abs() / expected.abs().max(1.));
            count += 1;
        };
        for _ in 0..2 {
            compare(0, radius(x, xbr), values.next().unwrap());
        }
        for _ in 0..2 {
            compare(1, theta(y, r), values.next().unwrap());
        }
        for _ in 0..2 {
            compare(
                2,
                f64::from(theta_f32(y as f32, r as f32)),
                values.next().unwrap(),
            );
        }
        compare(0, radial_residual(x, r, xbr), values.next().unwrap());
        compare(2, polar_residual(y, r, th), values.next().unwrap());
        compare(1, legacy_polar_residual(y, r, th), values.next().unwrap());
        for got in grid_coordinates(source_r as f32, th as f32, ph as f32, xbr).unwrap() {
            compare(3, f64::from(got), values.next().unwrap());
        }
        let v = std::array::from_fn(|_| values.next().unwrap());
        for got in grid_vector_to_ks(v, x, y, xbr) {
            compare(4, got, values.next().unwrap());
        }
        assert!(values.next().is_none());
    }
    eprintln!("THICKDISK maximum scaled radial, double polar, single polar, inverse and vector errors: {maxima:?}");
    assert_eq!(count, 960);
    for (error, tol) in maxima.into_iter().zip([5e-14, 5e-14, 8e-7, 3e-6, 3e-7]) {
        assert!(error <= tol, "{error:e}");
    }
}

#[test]
fn reports_out_of_bracket_inputs_and_returns_finite_vectors_on_zero_grid_axes() {
    for (r, th) in [(0.5, 1.), (4., -0.2), (4., 3.2)] {
        assert!(grid_coordinates(r, th, 0., 25.).is_none());
    }
    for (x, y) in [(0., 0.), (1., 0.), (0., 0.3)] {
        assert!(grid_vector_to_ks([1., 2., 3., 4.], x, y, 25.)
            .iter()
            .all(|v| v.is_finite()));
    }
}
