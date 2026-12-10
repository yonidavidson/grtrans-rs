use grtrans_physics::models::harmpi::{DumpHeader, GridPoint};

#[test]
fn bl3_forward_inverse_and_vector_transforms_match_fortran() {
    let mut map = None;
    let mut maxima = [0f64; 5];
    let mut count = 0;
    let mut numeric =
        include_str!("../../../reference/fixtures/fortran/harmpi_bl3_numeric_vectors.txt").lines();
    for line in
        include_str!("../../../reference/fixtures/fortran/harmpi_bl3_grid_coordinates.txt").lines()
    {
        if let Some(header) = line.strip_prefix("header ") {
            map = DumpHeader::read(&mut header.as_bytes())
                .unwrap()
                .bl3_coordinates()
                .unwrap();
            assert!(map.is_some());
            continue;
        }
        let m = map.as_ref().unwrap();
        let mut f = line.split_whitespace().map(|v| v.parse::<f64>().unwrap());
        let [x, y, r, theta, phi, rad, r_scalar, dr, dr_scalar, angle, cyl, dt] =
            std::array::from_fn(|_| f.next().unwrap());
        let expected_grid: [f64; 3] = std::array::from_fn(|_| f.next().unwrap());
        let v = std::array::from_fn(|_| f.next().unwrap());
        let expected_vector: [f64; 4] = std::array::from_fn(|_| f.next().unwrap());
        assert!(f.next().is_none());
        let scaled = |a: f64, b: f64| {
            assert!(a.is_finite() && b.is_finite());
            (a - b).abs() / b.abs().max(1.)
        };
        for (got, want) in [
            (m.radius(x), rad),
            (m.radius(x), r_scalar),
            (m.radial_residual(x, r), dr),
            (m.radial_residual(x, r), dr_scalar),
        ] {
            maxima[0] = maxima[0].max(scaled(got, want));
        }
        for (got, want) in [
            (m.theta(y, rad), angle),
            (m.cylindrical_theta(y, rad), cyl),
            (m.polar_residual(y, rad, theta), dt),
        ] {
            maxima[1] = maxima[1].max(scaled(got, want));
        }
        let grid = m
            .grid_coordinates(r as f32, theta as f32, phi as f32)
            .unwrap();
        for (got, want) in grid.into_iter().zip(expected_grid) {
            maxima[2] = maxima[2].max(scaled(f64::from(got), want));
        }
        let mut derivatives = [0.; 16];
        let j = (count % 12 + 1) as f32;
        derivatives[5] = j * 0.77;
        derivatives[9] = (j - 4.) * (-0.19);
        derivatives[10] = (j + 2.) * 0.42;
        let point = GridPoint {
            coordinates: [0.; 6],
            metric_cov: [0.; 10],
            metric_con: [0.; 10],
            determinant: 1.,
            derivatives,
        };
        for (got, want) in m
            .grid_vector_to_ks(v, x, y, Some(&point))
            .into_iter()
            .zip(expected_vector)
        {
            maxima[3] = maxima[3].max(scaled(got, want));
        }
        let mut wants = numeric
            .next()
            .unwrap()
            .split_whitespace()
            .map(|w| w.parse().unwrap());
        for got in m.grid_vector_to_ks(v, x, y, None) {
            maxima[4] = maxima[4].max(scaled(got, wants.next().unwrap()));
        }
        assert!(wants.next().is_none());
        count += 1;
    }
    assert_eq!(count, 24);
    assert!(numeric.next().is_none());
    eprintln!("max scaled radius, angles, inverse, supplied and numerical vectors {maxima:?}");
    assert!(
        maxima[0] < 5e-13
            && maxima[1] < 1e-11
            && maxima[2] < 1e-6
            && maxima[3] == 0.
            && maxima[4] < 1e-5
    );
    let m = map.unwrap();
    assert!(m.grid_coordinates(0.5, 1., 0.).is_none());
    assert!(m.grid_coordinates(2., -0.2, 0.).is_none());
    assert!(m.derivatives(0., 0.).into_iter().all(f64::is_finite));
}
