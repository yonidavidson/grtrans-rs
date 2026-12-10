use grtrans_physics::models::iharm::{shifted_polar_residual, Header};
use std::io::Cursor;

#[test]
fn compares_iharm_coordinate_maps_with_fortran() {
    let mut maxima = [[0_f64; 4]; 2];
    let mut cases = [0; 2];
    for line in include_str!("../../../reference/fixtures/fortran/iharm_coordinates.txt").lines() {
        let mut fields = line.split_whitespace();
        let mode: usize = fields.next().unwrap().parse().unwrap();
        let mut values = fields.map(|s| s.parse::<f64>().unwrap());
        let [slope, smooth, xt, power, start] = std::array::from_fn(|_| values.next().unwrap());
        let header =
            format!("0 2 2 2 .7 {slope} 1.4 {smooth} {xt} {power} {start} {mode} 0 0 8 1 100");
        let h = Header::read(&mut Cursor::new(header)).unwrap();
        let [r, theta, phi, radial, polar] = std::array::from_fn(|_| values.next().unwrap());
        let mut compare = |kind: usize, actual: f64, expected: f64| {
            assert!(actual.is_finite() && expected.is_finite());
            let error = (actual - expected).abs() / expected.abs().max(1.);
            maxima[mode][kind] = maxima[mode][kind].max(error);
        };
        compare(0, h.theta(radial, polar), values.next().unwrap());
        compare(
            1,
            shifted_polar_residual(polar, theta, slope),
            values.next().unwrap(),
        );
        compare(
            1,
            h.polar_residual(radial, polar, theta),
            values.next().unwrap(),
        );
        for coord in h.grid_coordinates(r as f32, theta as f32, phi as f32) {
            compare(2, f64::from(coord), values.next().unwrap());
        }
        let v = std::array::from_fn(|_| values.next().unwrap());
        let ks = if mode == 1 {
            h.mmks_vector_to_ks(v, radial, polar)
        } else {
            h.mks_vector_to_ks(v, r as f32, polar as f32)
        };
        for component in ks {
            compare(3, component, values.next().unwrap());
        }
        assert!(values.next().is_none());
        cases[mode] += 1;
    }
    eprintln!("Maximum scaled errors (angle, residual, inverse, vector) by metric: {maxima:?}");
    assert_eq!(cases, [30, 30]);
    for row in maxima {
        for (error, tol) in row.into_iter().zip([3e-7, 3e-7, 2e-6, 2e-6]) {
            assert!(error <= tol, "{error:e} exceeds {tol:e}");
        }
    }
}

#[test]
fn zero_coordinate_in_mmks_has_finite_vector_components() {
    let h = Header::read(&mut Cursor::new(
        "0 2 2 2 .7 .3 1.4 .5 .8 6 .2 1 0 0 8 1 100",
    ))
    .unwrap();
    for (x1, x2) in [(0., 0.), (0., 0.2), (2., 0.)] {
        let [t, r, theta, phi] = h.mmks_vector_to_ks([4., 3., 2., 1.], x1, x2);
        assert_eq!([t, r, phi], [4., 3. * x1.exp(), 1.]);
        assert!(theta.is_finite());
    }
}
