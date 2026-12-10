use grtrans_physics::models::{mb09, thickdisk};

#[test]
fn reads_both_native_coordinate_grids() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/mckinney_grid.txt").lines();
    let mut counts = [0; 2];
    while let Some(case) = lines.next() {
        let hex = lines.next().unwrap();
        let bytes: Vec<_> = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
            .collect();
        for grid in [
            mb09::CoordinateGrid::read(&bytes),
            thickdisk::CoordinateGrid::read(&bytes),
        ] {
            let grid = grid.unwrap();
            let dims: Vec<usize> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(grid.dimensions, dims.as_slice(), "{case}");
            let cells = dims.iter().product::<usize>();
            for coord in &grid.coordinates {
                assert_eq!(coord.len(), cells);
            }
            for i in 0..cells {
                let mut values = lines.next().unwrap().split_whitespace();
                for axis in &grid.coordinates {
                    let expected: f64 = values.next().unwrap().parse().unwrap();
                    assert_eq!(axis[i].to_bits(), expected.to_bits(), "{case} cell {i}");
                    counts[1] += 1;
                }
                assert!(values.next().is_none());
            }
        }
        for end in 0..bytes.len() {
            assert!(
                mb09::CoordinateGrid::read(&bytes[..end]).is_err(),
                "{case} length {end}"
            );
        }
        let mut damaged = bytes;
        *damaged.last_mut().unwrap() ^= 1;
        assert!(mb09::CoordinateGrid::read(&damaged).is_err());
        counts[0] += 1;
    }
    assert_eq!(counts, [12, 432]);
}

#[test]
fn rejects_invalid_dimensions_before_reading_coordinates() {
    for dims in [[-1_i32, 1, 1], [i32::MAX, i32::MAX, 3]] {
        let bytes = [&[12][..], &dims, &[12]]
            .concat()
            .into_iter()
            .flat_map(i32::to_le_bytes)
            .collect::<Vec<_>>();
        assert!(mb09::CoordinateGrid::read(&bytes).is_err());
    }
}
