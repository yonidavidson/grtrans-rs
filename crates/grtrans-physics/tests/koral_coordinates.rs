use grtrans_physics::models::koral::{Geometry, Header};

#[test]
fn both_native_polar_maps_match_at_the_axis_equator_and_outer_radii() {
    let mut maxima = [0_f64; 3];
    let mut finite = 0;
    let mut nonfinite = 0;
    for line in include_str!("../../../reference/fixtures/fortran/koral_coordinates.txt").lines() {
        let mut f = line.split_whitespace().map(|s| s.parse::<f64>().unwrap());
        let [h, a, b, p, r, x, th, t2, t3, p2, p3, back2, back3] =
            std::array::from_fn(|_| f.next().unwrap());
        for (geometry, expected) in [
            (Geometry::Axisymmetric, [t2, p2, back2]),
            (Geometry::Volume, [t3, p3, back3]),
        ] {
            let phi = if geometry == Geometry::Volume {
                " 8"
            } else {
                ""
            };
            let header = format!("0 20 12{phi} 0.9 1.3333 0 {h} {a} {b} {p}");
            let g = Header::read(&mut header.as_bytes(), geometry, false)
                .unwrap()
                .grid;
            let r = r as f32;
            let angle = g.polar_angle(x as f32, r);
            for (j, (got, want)) in [
                angle,
                g.polar_coordinate(th as f32, r),
                g.polar_coordinate(angle, r),
            ]
            .into_iter()
            .map(f64::from)
            .zip(expected)
            .enumerate()
            {
                if want.is_finite() {
                    assert!(got.is_finite());
                    finite += 1;
                    maxima[j] = maxima[j].max((got - want).abs());
                } else {
                    assert!(got == want || got.is_nan() && want.is_nan());
                    nonfinite += 1;
                }
            }
        }
    }
    eprintln!("finite {finite}, nonfinite {nonfinite}, maximum absolute angular, inverse and round-trip errors {maxima:?}");
    assert_eq!((finite, nonfinite), (384, 48));
    assert!(maxima.into_iter().all(|delta| delta < 1e-6));
}
