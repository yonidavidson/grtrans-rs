use grtrans_core::four_vector::FourVector;
use grtrans_geodesics::{rays::Ray, tabulated::TabulatedRay};
use std::io::{Cursor, ErrorKind};

fn compare(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (a, b) in actual.iter().zip(expected) {
        assert!((a - b).abs() < 3e-14, "{a} vs {b}");
    }
}

#[test]
fn reads_consecutive_rays_and_matches_fortran_interpolation() {
    let mut input = Cursor::new(include_bytes!(
        "../../../reference/upstream/geodesic_records.in"
    ));
    let expected = include_str!("../../../reference/fixtures/fortran/geodesic_records.txt");
    let mut rows = expected.lines().map(|l| {
        l.split_whitespace()
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    });
    for _ in 0..2 {
        let tab = TabulatedRay::read(&mut input).unwrap();
        compare(
            &[tab.alpha, tab.beta, tab.x.len() as f64],
            &rows.next().unwrap(),
        );
        let mut ray = Ray {
            a: 0.6,
            npts: tab.x.len(),
            lambda: tab.lambda.clone(),
            ..Default::default()
        };
        for (i, &x) in tab.x.iter().enumerate() {
            let row = rows.next().unwrap();
            compare(&x, &row[..4]);
            compare(
                &[tab.lambda[i], tab.polar_turns[i], tab.radial_turns[i]],
                &row[4..],
            );
            ray.x.push(FourVector::flat(x));
            ray.k.push(FourVector::flat(
                [1., -0.2, 0.03, 0.5].map(|v| v * (i + 1) as f64),
            ));
        }
        compare(
            &[ray.initial_time(false), ray.initial_time(true)],
            &rows.next().unwrap(),
        );
        let (mut index, mut tab_index) = (25, 25);
        for _ in 0..4 {
            let row = rows.next().unwrap();
            let (x, k) = ray.point_at(row[0], &mut index).unwrap();
            let tx = tab.position_at(row[0], &mut tab_index).unwrap();
            assert_eq!((index, tab_index), (row[1] as isize, row[1] as isize));
            compare(&tx, &row[2..6]);
            compare(&x.data, &row[2..6]);
            compare(&k.data, &row[6..]);
        }
        assert!(ray.point_at(-10., &mut index).is_none());
    }
    assert!(rows.next().is_none());
    assert_eq!(
        TabulatedRay::read(&mut input).unwrap_err().kind(),
        ErrorKind::UnexpectedEof
    );
    assert!(TabulatedRay::read(&mut Cursor::new("1 2 1\n, 3 4")).is_err());
    assert_eq!(Ray::default().initial_time(true), 0.);
}
