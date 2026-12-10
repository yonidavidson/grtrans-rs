use grtrans_physics::models::mb09::coordinates as map;

#[test]
fn compares_mb09_coordinate_routines_with_fortran() {
    let mut maxima = [0_f64; 5];
    let mut count = 0;
    for line in include_str!("../../../reference/fixtures/fortran/mb09_coordinates.txt").lines() {
        let mut values = line.split_whitespace().map(|s| s.parse::<f64>().unwrap());
        let [xbr, x, y, r, source_r, th, ph] = std::array::from_fn(|_| values.next().unwrap());
        let mut compare = |group: usize, v: f64, target: f64| {
            assert!(v.is_finite() && target.is_finite());
            maxima[group] = maxima[group].max((v - target).abs() / target.abs().max(1.));
            count += 1;
        };
        // The fixture contains both the scalar result and the corresponding
        // element from the original Fortran array overload.
        for (group, v) in [
            (0, map::radius(x, xbr)),
            (1, map::theta(y, r)),
            (2, f64::from(map::theta_f32(y as f32, r as f32))),
            (1, map::theta_mks6(y, r)),
            (2, f64::from(map::theta_mks6_f32(y as f32, r as f32))),
        ] {
            compare(group, v, values.next().unwrap());
            compare(group, v, values.next().unwrap());
        }
        for (group, v) in [
            (0, map::radial_residual(x, r, xbr)),
            (2, map::polar_residual_f32(y, r, th)),
            (1, map::polar_residual(y, r, th)),
        ] {
            compare(group, v, values.next().unwrap());
        }
        for coord in map::grid_coordinates(source_r as f32, th as f32, ph as f32, xbr).unwrap() {
            compare(3, f64::from(coord), values.next().unwrap());
        }
        let v = std::array::from_fn(|_| values.next().unwrap());
        for component in map::grid_vector_to_ks(v, x, y, xbr) {
            compare(4, component, values.next().unwrap());
        }
        assert!(values.next().is_none());
    }
    eprintln!("MB09 maximum scaled radial, double polar, single polar, inverse and vector errors: {maxima:?}");
    assert_eq!(count, 1200);
    for (err, tol) in maxima.into_iter().zip([5e-14, 5e-14, 8e-7, 3e-6, 3e-7]) {
        assert!(err <= tol, "{err:e}");
    }
}
