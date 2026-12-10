use grtrans_physics::models::{
    thickdisk::{read_fieldline_dump, DumpFormat},
    ByteOrder,
};
use std::fmt::Write;

fn file(cols: usize, outer: usize, fmt: DumpFormat) -> (Vec<u8>, Vec<[f64; 6]>) {
    let mut data = format!(
        "8.25 4 3 2 0 0 0 1 1 1 0 1.375 0.625 0 1 {outer} 0.3 1 9 1 0 0 0 0 0 0 0 0 0 {cols}\n"
    )
    .into_bytes();
    let mut points = Vec::new();
    let mut slab = String::new();
    for j in 0..24 {
        let i = j + 1;
        let x = [0.875_f64, 1.75, 2.25, 6.7][j % 4];
        let y = [0.125, 0.5, 0.875][j / 4 % 3];
        let iz = (j / 12) as f64;
        points.push([x, y, 0.125 + 0.5 * iz, x.exp() + 0.125, 0.375, 0.5 + iz]);
        let mut row: Vec<f32> = (1..=cols).map(|k| (i + 3 * k) as f32 / 64.).collect();
        row[4] = 1.25 + i as f32 / 128.;
        row[5..8].copy_from_slice(&[0.0078125, -0.00390625, 0.015625]);
        let amplitude = if i % 2 == 0 { 0.5 } else { 1e-8 };
        row[8..11].copy_from_slice(&[0.5, -0.25, 0.125].map(|v| v * amplitude));
        for v in row {
            match fmt {
                DumpFormat::Binary(ByteOrder::Little) => data.extend(v.to_le_bytes()),
                DumpFormat::Binary(ByteOrder::Big) => data.extend(v.to_be_bytes()),
                DumpFormat::Formatted => write!(slab, "{v:e} ").unwrap(),
            }
        }
        if matches!(fmt, DumpFormat::Formatted) {
            if i % 4 == 2 {
                slab.push('\n');
            }
            if i % 4 == 0 {
                slab.push_str("-123456\n");
                data.extend(slab.as_bytes());
                slab.clear();
            }
        }
    }
    (data, points)
}

#[test]
fn fieldline_vectors_pressure_and_magnetization_floor_match_fortran() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/thickdisk_fieldline.txt").lines();
    let mut maxima = [0f64; 3];
    let mut count = 0;
    let mut floored = 0;
    while let Some(line) = lines.next() {
        let mut f = line.split_whitespace();
        assert_eq!(f.next(), Some("case"));
        let [cols, outer, flag] =
            std::array::from_fn(|_| f.next().unwrap().parse::<usize>().unwrap());
        let expected: Vec<Vec<f64>> = lines
            .by_ref()
            .take(24)
            .map(|s| s.split_whitespace().map(|v| v.parse().unwrap()).collect())
            .collect();
        for fmt in [
            DumpFormat::Formatted,
            DumpFormat::Binary(ByteOrder::Little),
            DumpFormat::Binary(ByteOrder::Big),
        ] {
            let (data, points) = file(cols, outer, fmt);
            let dump = read_fieldline_dump(&data, fmt, &points, flag == 1).unwrap();
            assert_eq!(dump.header.time, 8.25);
            assert_eq!(dump.cells.len(), expected.len());
            for (c, want) in dump.cells.iter().zip(&expected) {
                assert_eq!([c.density, c.pressure], want[1..3]);
                if c.density == f64::from(1e-18_f32) {
                    assert_eq!(flag, 1);
                    floored += 1;
                }
                assert_eq!(c.velocity.metric, c.magnetic.metric);
                let values = [c.theta, c.density, c.pressure]
                    .into_iter()
                    .chain(c.velocity.data)
                    .chain(c.magnetic.data)
                    .chain(c.magnetic.metric.0);
                for (j, (got, &w)) in values.zip(want).enumerate() {
                    assert!(got.is_finite() && w.is_finite());
                    let group = if j < 3 {
                        0
                    } else if j < 11 {
                        1
                    } else {
                        2
                    };
                    maxima[group] = maxima[group].max((got - w).abs() / w.abs().max(1.));
                    count += 1;
                }
            }
            assert!(read_fieldline_dump(&data, fmt, &points[..23], false).is_err());
            assert!(read_fieldline_dump(&data[..data.len() / 2], fmt, &points, false).is_err());
        }
    }
    eprintln!("checked {count} values and {floored} floored cells, scaled field, vector and metric errors {maxima:?}");
    assert_eq!(count, 12096);
    assert!(floored > 0 && floored < 288);
    assert!(maxima[0] < 1e-12 && maxima[1] < 2e-7 && maxima[2] < 1e-12);
}
