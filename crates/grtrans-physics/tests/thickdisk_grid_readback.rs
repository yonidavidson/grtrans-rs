use grtrans_physics::models::{
    thickdisk::{read_grid_dump, DumpFormat},
    ByteOrder,
};
use std::fmt::Write;

fn dump(nx: usize, ny: usize, nz: usize, cols: usize, format: DumpFormat) -> Vec<u8> {
    let mut data = format!(
        "12.75 {nx} {ny} {nz} 0 0 0 1 1 1 0 1.5 0.5 0 1 100 0.3 1 9 1 0 0 0 0 0 0 0 0 0 {cols}\n"
    )
    .into_bytes();
    let mut slab = String::new();
    for i in 1..=nx * ny * nz {
        for j in 1..=cols {
            let v = (31. * i as f64 - 7. * j as f64) / 128.;
            match format {
                DumpFormat::Binary(ByteOrder::Little) => data.extend(v.to_le_bytes()),
                DumpFormat::Binary(ByteOrder::Big) => data.extend(v.to_be_bytes()),
                DumpFormat::Formatted => write!(slab, "{v} ").unwrap(),
            }
        }
        if matches!(format, DumpFormat::Formatted) {
            if i % nx == nx / 2 {
                slab.push('\n');
            }
            if i % nx == 0 {
                slab.push_str("-123456 ! extra field on the last slab record\n");
                data.extend(slab.as_bytes());
                slab.clear();
            }
        }
    }
    data
}

#[test]
fn full_geometry_streams_match_original_and_rectangular_format_correction() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/thickdisk_grid_readback.txt").lines();
    let mut compared = 0;
    while let Some(case) = lines.next() {
        let mut fields = case.split_whitespace();
        assert_eq!(fields.next(), Some("case"));
        let [nx, ny, nz, cols] =
            std::array::from_fn(|_| fields.next().unwrap().parse::<usize>().unwrap());
        let time = fields.next().unwrap().parse::<f64>().unwrap();
        let expected: Vec<[f64; 6]> = lines
            .by_ref()
            .take(nx * ny * nz)
            .map(|line| {
                let mut f = line.split_whitespace();
                std::array::from_fn(|_| f.next().unwrap().parse().unwrap())
            })
            .collect();
        for format in [
            DumpFormat::Formatted,
            DumpFormat::Binary(ByteOrder::Little),
            DumpFormat::Binary(ByteOrder::Big),
        ] {
            let data = dump(nx, ny, nz, cols, format);
            let result = read_grid_dump(&data, format).unwrap();
            assert_eq!(result.header.time, time);
            assert_eq!(result.header.dims, [nx, ny, nz]);
            assert_eq!(result.coordinates, expected);
            compared += 6 * result.coordinates.len();
            assert!(read_grid_dump(&data[..data.len() / 2], format).is_err());
        }
    }
    assert_eq!(compared, 2592);
}

#[test]
fn padded_binary_header_reproduces_the_native_stream_offset() {
    // The original consumes its computed header length, eight bytes short of
    // the physical record boundary in these files. Its coordinates shift by
    // one double. The native driver's padded mode reproduces this case.
    let format = DumpFormat::Binary(ByteOrder::Little);
    for cols in [53, 56] {
        let mut data = dump(4, 4, 3, cols, format);
        let newline = data.iter().position(|&b| b == b'\n').unwrap();
        data.splice(newline..newline, b"        ".iter().copied());
        let result = read_grid_dump(&data, format).unwrap();
        assert_eq!(result.header.legacy_header_length, newline + 1);
        for (j, point) in result.coordinates.iter().enumerate() {
            let i = (j + 1) as f64;
            assert_eq!(
                *point,
                std::array::from_fn(|k| (31. * i - 7. * (k + 3) as f64) / 128.)
            );
        }
    }
}
