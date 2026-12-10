use grtrans_physics::models::{harmpi::read_grid, ByteOrder};
use std::io::{Cursor, ErrorKind, Read};

#[test]
fn decode_both_native_metric_grids() {
    let reference = include_str!("../../../reference/fixtures/fortran/harmpi_grid.txt");
    for order in [ByteOrder::Little, ByteOrder::Big] {
        let mut data = b"unparsed grid prefix\n".to_vec();
        for cell in 1..=12 {
            for col in 1..=58 {
                let sign = if col % 2 == 0 { 1. } else { -1. };
                let value = sign * (100 * cell + col) as f32 * 0.03125;
                data.extend_from_slice(&match order {
                    ByteOrder::Little => value.to_le_bytes(),
                    ByteOrder::Big => value.to_be_bytes(),
                });
            }
        }
        let end = data.len();
        data.extend_from_slice(b"suffix");
        let mut stream = Cursor::new(data.as_slice());
        let grid = read_grid(&mut stream, [2, 2, 3], order).unwrap();
        assert_eq!(grid.len(), 12);
        for (cell, line) in grid.iter().zip(reference.lines()) {
            let expected: Vec<f32> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let got: Vec<f32> = cell
                .coordinates
                .into_iter()
                .chain(cell.metric_cov)
                .chain(cell.metric_con)
                .chain([cell.determinant])
                .chain(cell.derivatives)
                .collect();
            assert_eq!(got, expected);
        }
        let mut tail = Vec::new();
        stream.read_to_end(&mut tail).unwrap();
        assert_eq!(tail, b"suffix");
        assert_eq!(
            read_grid(&mut &data[..end - 1], [2, 2, 3], order)
                .unwrap_err()
                .kind(),
            ErrorKind::UnexpectedEof
        );
        assert_eq!(
            read_grid(&mut &data[..], [usize::MAX, 2, 1], order)
                .unwrap_err()
                .kind(),
            ErrorKind::InvalidInput
        );
    }
}
