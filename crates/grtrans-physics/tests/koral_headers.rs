use grtrans_physics::models::koral::{Geometry, Header};
use std::io::{BufRead, Cursor};

#[test]
fn read_native_headers_and_leave_stream_at_first_cell() {
    let fixture = include_str!("../../../reference/fixtures/fortran/koral_headers.txt");
    assert_eq!(fixture.lines().count(), 4);
    for line in fixture.lines() {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let mut text = String::from("1.75D1,13,21,\n");
        let geometry = if v[0] == 3. {
            text.push_str("7,\n");
            Geometry::Volume
        } else {
            Geometry::Axisymmetric
        };
        text.push_str("-0.923456789D0, 3e6, 0.123456789, 0.87, 2*0.375, 1.875\n");
        let binned = v[1] == 1.;
        if binned {
            text.push_str("8, 1.89D0, 9.61D4\n");
        }
        text.push_str("cell data\n");
        let mut reader = Cursor::new(text);
        let Header { time, grid: g } = Header::read(&mut reader, geometry, binned).unwrap();
        assert_eq!(time, 17.5);
        assert_eq!([g.nr, g.nth, g.nphi, g.bins].map(|x| x as f64), v[2..6]);
        assert_eq!(
            [g.spin, g.offset, g.h, g.a, g.b, g.p, g.min, g.max].map(f64::from),
            v[6..]
        );
        assert_eq!(reader.lines().next().unwrap().unwrap(), "cell data");
    }
}
