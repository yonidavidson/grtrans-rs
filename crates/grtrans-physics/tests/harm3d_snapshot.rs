use grtrans_physics::models::harm3d::{
    read_binary_primitives, read_formatted_snapshot, ByteOrder, SnapshotCell,
};
use std::io::{Cursor, Read, Write};

const DIMS: [usize; 3] = [2, 2, 48];

fn row(i: i32, binary: bool) -> [f64; 35] {
    let mut row = std::array::from_fn(|k| f64::from(i - 3 * (k as i32 + 1)) / 32. + 2f64.powi(-39));
    let start = if binary { 3 } else { 0 };
    row[start..start + 3].copy_from_slice(&[
        1.25 + f64::from(i) / 256.,
        f64::from(1 + i % 15) / 16.,
        f64::from(i - 50) / 32.,
    ]);
    if !binary {
        row[3..6].copy_from_slice(&[
            3. + f64::from(i) / 128.,
            f64::from(1 + i % 20) / 8.,
            f64::from(80 - i) / 16.,
        ]);
    }
    match i % 4 {
        0 => row[10] = 0.,
        1 => row[10] = -1.,
        2 => row[10] = 1e-19,
        _ => (),
    }
    row
}

fn fields(line: &str) -> impl Iterator<Item = f64> + '_ {
    line.split_whitespace().map(|s| s.parse().unwrap())
}

fn compare(cell: SnapshotCell, expected: impl Iterator<Item = f64>, maxima: &mut [f64; 4]) {
    let mut expected = expected;
    let mut measure = |k: usize, v: f64| {
        let want = expected.next().unwrap();
        assert!(v.is_finite() && want.is_finite());
        maxima[k] = maxima[k].max((v - want).abs() / want.abs().max(1.));
    };
    for x in cell
        .coordinates
        .into_iter()
        .chain([cell.radius, cell.theta, cell.phi])
    {
        measure(0, x.into());
    }
    for x in [cell.density, cell.energy] {
        measure(1, x);
    }
    for x in cell.velocity.data.into_iter().chain(cell.magnetic.data) {
        measure(2, x);
    }
    for x in cell
        .velocity
        .metric
        .0
        .into_iter()
        .chain(cell.magnetic.metric.0)
    {
        measure(3, x);
    }
    assert!(expected.next().is_none());
}

#[test]
fn binary_fields_and_boyer_lindquist_results_match_fortran_in_both_byte_orders() {
    let mut maxima = [0.; 4];
    for order in [ByteOrder::Little, ByteOrder::Big] {
        let mut data = b"unused header\n".to_vec();
        for i in 1..=192 {
            for x in row(i, true).map(|x| x as f32) {
                data.extend(match order {
                    ByteOrder::Little => x.to_le_bytes(),
                    ByteOrder::Big => x.to_be_bytes(),
                });
            }
        }
        assert!(
            read_binary_primitives(&mut Cursor::new(&data[..data.len() - 1]), DIMS, order).is_err()
        );
        data.extend(b"tail");
        let mut reader = Cursor::new(data);
        let cells = read_binary_primitives(&mut reader, DIMS, order).unwrap();
        let mut tail = Vec::new();
        reader.read_to_end(&mut tail).unwrap();
        assert_eq!(tail, b"tail");
        let mut lines =
            include_str!("../../../reference/fixtures/fortran/harm3d_snapshot_binary.txt").lines();
        for _ in 0..12 {
            let raw = fields(lines.next().unwrap());
            let mut output = fields(lines.next().unwrap());
            let i = output.next().unwrap() as usize;
            let c = cells[i - 1];
            assert!(c
                .grid
                .into_iter()
                .chain([c.density, c.energy])
                .chain(c.velocity)
                .chain(c.magnetic)
                .map(f64::from)
                .eq(raw));
            compare(c.to_snapshot(0.875), output, &mut maxima);
        }
        assert!(lines.next().is_none());
    }
    eprintln!("binary maximum scaled grid, primitive, vector and metric differences: {maxima:?}");
    for (error, tol) in maxima.into_iter().zip([3e-7, 0., 4e-6, 2e-6]) {
        assert!(error <= tol, "{error:e}");
    }
}

#[test]
fn formatted_timestamp_coordinates_and_boyer_lindquist_results_match_fortran() {
    let mut data = b"83.25 14*0\n".to_vec();
    for i in 1..=192 {
        for x in row(i, false) {
            write!(data, "{x:.17e} ").unwrap();
        }
        writeln!(data).unwrap();
    }
    let (t, cells) = read_formatted_snapshot(&mut Cursor::new(&data), DIMS, 0.875).unwrap();
    assert!(
        read_formatted_snapshot(&mut Cursor::new(&data[..data.len() / 2]), DIMS, 0.875).is_err()
    );
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/harm3d_snapshot_formatted.txt").lines();
    assert_eq!(t, fields(lines.next().unwrap()).next().unwrap());
    let mut maxima = [0.; 4];
    for _ in 0..12 {
        let mut output = fields(lines.next().unwrap());
        let i = output.next().unwrap() as usize;
        compare(cells[i - 1], output, &mut maxima);
    }
    assert!(lines.next().is_none());
    eprintln!(
        "formatted maximum scaled grid, primitive, vector and metric differences: {maxima:?}"
    );
    for (error, tol) in maxima.into_iter().zip([0., 0., 2e-12, 2e-6]) {
        assert!(error <= tol, "{error:e}");
    }
}
