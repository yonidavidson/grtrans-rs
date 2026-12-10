use grtrans_physics::models::{iharm::Header, ByteOrder};
use std::io::{Cursor, ErrorKind};

fn sample_stream(heated: usize, order: ByteOrder) -> Vec<u8> {
    let mut bytes = Vec::new();
    for i in 1..=256 {
        for k in 1..=13 + heated {
            let value = match k {
                1 => 1. + i as f32 / 256.,
                2 => (1 + i % 15) as f32 / 16.,
                3 => (i - 127) as f32 / 32.,
                _ => (i - 5 * k as i32) as f32 / 64.,
            };
            bytes.extend(match order {
                ByteOrder::Little => value.to_le_bytes(),
                ByteOrder::Big => value.to_be_bytes(),
            });
        }
    }
    bytes
}

#[test]
fn reads_iharm_cells_and_boyer_lindquist_vectors_like_fortran() {
    let reference = include_str!("../../../reference/fixtures/fortran/iharm_snapshot.txt");
    let mut maxima = [0_f64; 4];
    let mut compared = 0;
    for order in [ByteOrder::Little, ByteOrder::Big] {
        let mut rows = reference.lines();
        for mode in 0..2 {
            for heat in 0..2 {
                let header = format!(
                    "0 2 2 64 .875 .375 1.4 .5 .75 4 .5 {mode} {heat} 0 {} 2 20",
                    8 + heat
                );
                let h = Header::read(&mut Cursor::new(header)).unwrap();
                let mut bytes = sample_stream(heat, order);
                assert_eq!(
                    h.read_snapshot(&bytes[..bytes.len() - 1], order)
                        .unwrap_err()
                        .kind(),
                    ErrorKind::UnexpectedEof
                );
                bytes.extend_from_slice(&[1, 2, 3, 4]);
                let cells = h.read_snapshot(&bytes, order).unwrap();
                assert_eq!(cells.len(), 256);
                for _ in 0..12 {
                    let mut fields = rows.next().unwrap().split_whitespace();
                    assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), mode);
                    assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), heat);
                    let cell = &cells[fields.next().unwrap().parse::<usize>().unwrap() - 1];
                    let mut check = |group: usize, v: f64| {
                        let expected: f64 = fields.next().unwrap().parse().unwrap();
                        assert!(v.is_finite() && expected.is_finite());
                        maxima[group] =
                            maxima[group].max((v - expected).abs() / expected.abs().max(1.));
                        compared += 1;
                    };
                    let grid = cell.grid;
                    for v in grid
                        .coordinates
                        .into_iter()
                        .chain([grid.radius, grid.theta, grid.phi])
                    {
                        check(0, f64::from(v));
                    }
                    for v in [cell.density, cell.internal_energy] {
                        check(1, f64::from(v));
                    }
                    for v in cell.velocity.data.into_iter().chain(cell.magnetic.data) {
                        check(2, v);
                    }
                    for v in cell
                        .velocity
                        .metric
                        .0
                        .into_iter()
                        .chain(cell.magnetic.metric.0)
                    {
                        check(3, v);
                    }
                    assert_eq!(cell.electron_entropy.is_some(), heat == 1);
                    if let Some(entropy) = cell.electron_entropy {
                        check(1, f64::from(entropy));
                    }
                    assert!(fields.next().is_none());
                }
            }
        }
        assert!(rows.next().is_none());
    }
    eprintln!("IHARM maximum scaled grid, primitive, vector, metric error: {maxima:?}");
    assert_eq!(compared, 3504);
    for (error, tol) in maxima.into_iter().zip([2e-7, 0., 4e-6, 2e-6]) {
        assert!(error <= tol, "{error:e} exceeds {tol:e}");
    }
}
