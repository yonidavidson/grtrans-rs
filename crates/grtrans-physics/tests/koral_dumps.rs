use grtrans_physics::models::koral::{DumpLayout, RawDump};
use std::fmt::Write;
use std::io::Cursor;

fn snapshot(layout: DumpLayout, binned: bool, width: usize) -> String {
    let volume = layout != DumpLayout::Axisymmetric;
    let mut input = if volume {
        "17.5 2 4 2 .5 1 0 .35 .04 .12 1.25\n"
    } else {
        "17.5 2 4 .5 1 0 .35 .04 .12 1.25\n"
    }
    .to_owned();
    if binned {
        input.push_str("3 2 4096\n");
    }
    for i in 1..=if volume { 16 } else { 8 } {
        for k in 1..=width {
            write!(input, "{:.17e} ", (100 * i + k) as f64 / 7.).unwrap();
        }
        if i % 2 == 0 {
            input.push('\n');
        }
    }
    input
}

#[test]
fn native_dump_reader_arrays() {
    let fixture = include_str!("../../../reference/fixtures/fortran/koral_dumps.txt");
    let mut rows = fixture.lines();
    let mut checked = 0;
    for (case, (layout, width, binned)) in [
        (DumpLayout::Axisymmetric, 38, false),
        (DumpLayout::Axisymmetric, 45, true),
        (DumpLayout::VolumeShort, 23, false),
        (DumpLayout::VolumeLong, 38, false),
        (DumpLayout::VolumeLong, 45, true),
    ]
    .into_iter()
    .enumerate()
    {
        let input = snapshot(layout, binned, width);
        let dump = RawDump::read(&mut Cursor::new(input), layout, binned).unwrap();
        let bins = dump.header.grid.bins;
        assert_eq!(bins, if binned { 3 } else { 0 });
        assert_eq!(dump.electron_bins.len(), bins * dump.cells.len());
        for (i, cell) in dump.cells.iter().enumerate() {
            let v: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(v[..2], [(case + 1) as f64, (i + 1) as f64]);
            let mut actual = vec![dump.header.time, f64::from(cell.x1), f64::from(cell.x2)];
            if let Some([x3, _]) = cell.azimuth {
                actual.push(f64::from(x3));
            }
            actual.extend([f64::from(cell.radius), f64::from(cell.theta)]);
            if let Some([_, phi]) = cell.azimuth {
                actual.push(f64::from(phi));
            }
            actual.extend([cell.density, cell.electron_temperature]);
            actual.extend(cell.be);
            actual.extend(cell.velocity);
            actual.extend(cell.magnetic_field);
            actual.extend(&dump.electron_bins[i * bins..(i + 1) * bins]);
            assert_eq!(actual, v[2..], "layout {layout:?}, cell {i}");
            checked += actual.len();
        }
    }
    assert!(rows.next().is_none());
    eprintln!("compared {checked} native cell and time values");
}

#[test]
fn short_volume_has_no_binned_layout() {
    let input = snapshot(DumpLayout::VolumeShort, true, 23);
    let err = RawDump::read(&mut Cursor::new(input), DumpLayout::VolumeShort, true).unwrap_err();
    assert!(err.contains("no electron-bin columns"), "{err}");
}
