use grtrans_core::FourVector;
use grtrans_physics::models::harm3d::{
    grid_coordinates, grid_vector_to_ks, polar_residual, read_grid, ByteOrder, GridHeader,
};
use std::io::Cursor;

const FIXTURE: &str = include_str!("../../../reference/fixtures/fortran/harm3d_grid.txt");

fn records(name: &str) -> impl Iterator<Item = &str> {
    FIXTURE.lines().filter_map(move |line| {
        let (key, text) = line.split_once(' ')?;
        (key == name).then_some(text.trim())
    })
}

fn values(text: &str) -> Vec<f64> {
    text.split_whitespace()
        .map(|n| n.parse().unwrap())
        .collect()
}

fn bytes(name: &str) -> Vec<u8> {
    let hex = records(name).next().unwrap();
    assert!(hex.len().is_multiple_of(2));
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

#[test]
fn matches_both_header_layouts_and_coordinate_transforms() {
    let first = "2.3d1, 1,2,3, 2*0.5, -4.25,\n";
    let mut rows = records("header");
    for (n, tail) in [
        (15, "2.3-2, .1, .25, .625, 1.4, 0, .75, 0, unused"),
        (29, "2.3-2, .1, .25, 2*0, -.375, 1.333, 13*0, .45, 0"),
    ] {
        let header = GridHeader::read(&mut Cursor::new(format!("{first}{tail}\n")), n).unwrap();
        let expected = values(rows.next().unwrap());
        assert_eq!(header.time, 23.);
        assert_eq!(header.dimensions.map(|x| x as f64), expected[..3]);
        let remaining = [
            header.start.as_slice(),
            &header.spacing,
            &[header.spin, header.gamma, header.h],
        ]
        .concat();
        assert_eq!(
            remaining.iter().copied().map(f64::from).collect::<Vec<_>>(),
            expected[3..]
        );
    }
    assert!(rows.next().is_none());
    let [x, y, z] = grid_coordinates(9.1, 0.88, -2.3);
    let actual = [
        f64::from(x),
        f64::from(y),
        f64::from(z),
        polar_residual(0.17, 0.88),
    ];
    for (got, want) in actual
        .into_iter()
        .zip(values(records("map").next().unwrap()))
    {
        assert!((got - want).abs() <= 2e-7);
    }
    let v = FourVector::flat([0.3, 0.25, -0.111, 0.003]);
    for value in records("vector") {
        assert_eq!(grid_vector_to_ks(v, 9.1).data.as_slice(), values(value));
    }
}

#[test]
fn reads_original_grid_records_in_both_byte_orders_and_across_subrecords() {
    let expected = values(records("coordinates").next().unwrap());
    for (name, order) in [
        ("le", ByteOrder::Little),
        ("be", ByteOrder::Big),
        ("sub", ByteOrder::Little),
    ] {
        let data = bytes(name);
        let grid = read_grid(&data, [1, 2, 3], order).unwrap();
        assert_eq!(
            grid.into_iter()
                .flatten()
                .map(f64::from)
                .collect::<Vec<_>>(),
            expected
        );
        for end in 0..data.len() {
            assert!(read_grid(&data[..end], [1, 2, 3], order).is_err());
        }
        let mut bad = data.clone();
        *bad.last_mut().unwrap() ^= 1;
        assert!(read_grid(&bad, [1, 2, 3], order).is_err());
        assert!(read_grid(&data, [1, 2, 4], order).is_err());
    }
    assert!(read_grid(&[], [usize::MAX, 1, 2], ByteOrder::Little).is_err());
}
