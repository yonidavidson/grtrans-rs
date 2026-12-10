use grtrans_physics::models::harmpi::DumpHeader;
use std::io::Cursor;

#[test]
fn standalone_header_variants_match_native_assignments() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/harmpi_header.txt").lines();
    while let Some(title) = lines.next() {
        let length: usize = title.strip_prefix("header ").unwrap().parse().unwrap();
        let input = lines.next().unwrap();
        let ints: Vec<i32> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let reals: Vec<f64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let fields: Vec<f64> = input
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let encoded = input
            .split_whitespace()
            .collect::<Vec<_>>()
            .chunks(7)
            .map(|row| row.join(",").replace('E', "D"))
            .collect::<Vec<_>>()
            .join("\n");
        for bytes in [
            input.as_bytes().to_vec(),
            encoded.into_bytes(),
            [input.as_bytes(), b"\n\0\xff\0"].concat(),
        ] {
            let h = DumpHeader::read(&mut Cursor::new(bytes)).unwrap();
            assert_eq!(h.fields.len(), length);
            assert_eq!(h.fields, fields);
            let got: Vec<_> = h
                .tile_size
                .into_iter()
                .chain(h.dimensions)
                .chain(h.ghost_cells)
                .chain([
                    h.primitive_count,
                    h.total_entropy_flag,
                    h.heating_flag,
                    h.conduction_flag,
                    i32::from(h.small_dump),
                    h.columns as i32,
                ])
                .collect();
            assert_eq!(got, ints, "{title}");
            let got: Vec<_> = [h.time]
                .into_iter()
                .chain(h.start)
                .chain(h.spacing)
                .chain([f64::from(h.spin), h.gamma])
                .chain(h.radial_bounds)
                .chain([
                    h.slope,
                    h.radial_offset,
                    h.coordinate_system.unwrap_or(-99.),
                ])
                .collect();
            assert_eq!(got, reals, "{title}");
        }
    }
}
