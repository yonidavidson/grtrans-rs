use grtrans_physics::emissivity::{bbemis, fbbemis, fbbpolemis, rhoemis, Emis};

#[test]
fn standalone_coefficients_match_both_native_modules() {
    let lines: Vec<_> =
        include_str!("../../../reference/fixtures/fortran/blackbody_coefficients.txt")
            .lines()
            .collect();
    let mut count = 0;
    let mut max_relative = 0_f64;
    let (batches, remainder) = lines.as_chunks::<15>();
    assert!(remainder.is_empty());
    for batch in batches {
        let rows: Vec<Vec<f64>> = batch
            .iter()
            .map(|line| {
                line.split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect()
            })
            .collect();
        let column = |index: usize| rows.iter().map(|r| r[index]).collect::<Vec<_>>();
        let mut out = vec![[-777.; 11]; rows.len()];
        let mut factor = rows[0][3];
        match rows[0][0] as i32 {
            1 => rhoemis(&column(7), &column(8), &mut out),
            2 => bbemis(&column(5), &column(6), &mut out),
            3 => fbbemis(&column(5), &column(6), factor, &mut out),
            4 => fbbpolemis(
                &column(5),
                &column(6),
                &mut factor,
                &column(9),
                None,
                &mut out,
            ),
            _ => unreachable!(),
        }
        assert_eq!(factor, rows[0][4]);
        for (actual, row) in out.iter().zip(&rows) {
            for (&value, &reference) in actual.iter().zip(&row[10..]) {
                if reference.is_nan() {
                    assert!(value.is_nan());
                } else if reference == 0. || reference.is_infinite() {
                    assert_eq!(value, reference);
                } else {
                    let err = ((value - reference) / reference).abs();
                    assert!(
                        err < 3e-7,
                        "{row:?}, value {value}, expected {reference}, relative difference {err:e}"
                    );
                    max_relative = max_relative.max(err);
                }
                count += 1;
            }
        }
    }
    eprintln!("Compared {count} coefficients with maximum finite relative error {max_relative:e}");
    assert_eq!(count, 1980);
}

#[test]
fn bbpol_dispatch_writes_the_native_color_factor() {
    let mut model = Emis::select("BBPOL");
    model.initialize(1, &[1.], &[0.3], &[0.5]);
    model.tcgs[0] = 8000.;
    model.fcol = 0.5;
    model.calc_emissivity(&[1e14]);
    assert_eq!(model.fcol, 1.8);
    let mut factor = 2.;
    fbbpolemis(&[], &[], &mut factor, &[], None, &mut []);
    assert_eq!(factor, 1.8);
}
