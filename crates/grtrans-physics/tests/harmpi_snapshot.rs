use grtrans_physics::models::{
    harmpi::{read_grid, read_snapshot, DumpHeader},
    ByteOrder,
};
use std::io::ErrorKind;

fn append(buffer: &mut Vec<u8>, row: &[f32], order: ByteOrder) {
    for &v in row {
        buffer.extend(match order {
            ByteOrder::Little => v.to_le_bytes(),
            ByteOrder::Big => v.to_be_bytes(),
        });
    }
}

fn streams(compact: bool, cols: usize, order: ByteOrder) -> (Vec<u8>, Vec<u8>) {
    let mut dump = b"dump\n".to_vec();
    let mut grid = b"grid\n".to_vec();
    for i in 1..=320 {
        let ix = ((i - 1) / 80) as f32;
        let iy = (((i - 1) / 40) % 2) as f32;
        let iz = ((i - 1) % 40) as f32;
        let xyz = [
            1.25 + ix * 0.25,
            -0.375 + iy * 0.75,
            iz * 0.125,
            4. + ix,
            0.875 + iy,
            iz * 0.125,
        ];
        let mut row: Vec<f32> = (1..=cols).map(|j| (i + 3 * j) as f32 / 128.).collect();
        if !compact {
            row[3..9].copy_from_slice(&xyz);
        }
        if i % 2 == 0 {
            row[if compact { 1 } else { 10 }] = -0.25;
        }
        let mut g = [0f32; 58];
        g[3..9].copy_from_slice(&xyz);
        for (j, v) in [
            (9, -1.),
            (10, 0.0625),
            (13, 0.0625),
            (14, 1.25),
            (19, 1.5),
            (24, 2.),
            (25, -1.),
            (26, 0.03125),
            (41, 1.125),
            (47, 1.5 + ix * 0.25),
            (51, -0.0625),
            (52, 1. + iy * 0.25),
        ] {
            g[j] = v;
        }
        append(&mut dump, &row, order);
        append(&mut grid, &g, order);
    }
    (dump, grid)
}

#[test]
fn full_and_compact_snapshots_match_native_cells_in_both_byte_orders() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/harmpi_snapshot.txt").lines();
    let mut maxima = [0f64; 3];
    let mut compared = 0;
    while let Some(line) = lines.next() {
        let mut fields = line.split_whitespace();
        assert_eq!(fields.next(), Some("header"));
        let compact = fields.next() == Some("1");
        let _geometry = fields.next().unwrap();
        let heating = fields.next().unwrap() != "0";
        let text = fields.collect::<Vec<_>>().join(" ");
        let hdr = DumpHeader::read(&mut text.as_bytes()).unwrap();
        let rows: Vec<_> = lines.by_ref().take(8).collect();
        assert_eq!(rows.len(), 8);
        for order in [ByteOrder::Little, ByteOrder::Big] {
            let (mut dump, g) = streams(compact, hdr.columns, order);
            let grid = compact.then(|| read_grid(&mut &g[..], [4, 2, 40], order).unwrap());
            let truncated = dump.len() - 1;
            dump.push(123);
            let mut input = &dump[..];
            let cells = read_snapshot(&mut input, &hdr, grid.as_deref(), order).unwrap();
            assert_eq!(input, &[123]);
            assert_eq!(cells.len(), 320);
            for row in &rows {
                let mut f = row.split_whitespace();
                let i = f.next().unwrap().parse::<usize>().unwrap() - 1;
                let c = &cells[i];
                let mut check = |v: f64, group: usize| {
                    let want = f.next().unwrap().parse::<f64>().unwrap();
                    assert!(v.is_finite() && want.is_finite(), "{i} {group}");
                    maxima[group] = maxima[group].max((v - want).abs() / want.abs().max(1.));
                    compared += 1;
                };
                for v in c
                    .coordinates
                    .map(f64::from)
                    .into_iter()
                    .chain([c.density, c.energy])
                {
                    check(v, 0);
                }
                for v in c.velocity.data.into_iter().chain(c.magnetic.data) {
                    check(v, 1);
                }
                for v in c.velocity.metric.0 {
                    check(v, 2);
                }
                assert_eq!(c.magnetic.metric, c.velocity.metric);
                assert_eq!(c.entropy.is_some(), heating);
                for v in c.entropy.into_iter().flatten() {
                    check(v, 0);
                }
                assert!(f.next().is_none());
            }
            assert_eq!(
                read_snapshot(&mut &dump[..truncated], &hdr, grid.as_deref(), order)
                    .unwrap_err()
                    .kind(),
                ErrorKind::UnexpectedEof
            );
            let mismatch = if compact { None } else { Some(&[][..]) };
            assert_eq!(
                read_snapshot(&mut &dump[..], &hdr, mismatch, order)
                    .unwrap_err()
                    .kind(),
                ErrorKind::InvalidInput
            );
        }
    }
    eprintln!("checked {compared} values, scaled field, vector and metric errors {maxima:?}");
    assert_eq!(compared, 5504);
    assert!(maxima[0] == 0. && maxima[1] < 2e-7 && maxima[2] < 5e-7);
}
