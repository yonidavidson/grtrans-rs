use grtrans_transfer::odepack::{HistoryError, HistoryStep, Method};

#[test]
fn saved_coefficients_and_interpolated_derivatives_match_fortran() {
    let mut el = [[-81.25; 13]; 12];
    let mut test = [[-91.5; 3]; 12];
    let mut columns = Vec::new();
    let mut row = 0;
    let mut history = None;
    let mut status_counts = [0; 3];
    let mut coefficient_count = 0;
    let mut worst = 0_f64;
    for line in include_str!("../../../reference/fixtures/fortran/odepack_history.txt").lines() {
        let mut fields = line.split_whitespace();
        match fields.next().unwrap() {
            "method" => {
                let method = match fields.next().unwrap() {
                    "1" => Method::Adams,
                    "2" => Method::Bdf,
                    other => panic!("unknown method {other}"),
                };
                method.write_coefficients(&mut el, &mut test);
                row = 0;
            }
            "coef" => {
                for &actual in el[row].iter().chain(&test[row]) {
                    let expected: f64 = fields.next().unwrap().parse().unwrap();
                    assert_eq!(actual, expected, "{line}");
                    coefficient_count += 1;
                }
                row += 1;
            }
            "column" => {
                columns.extend(fields.by_ref().map(|word| word.parse::<f64>().unwrap()));
            }
            "step" => {
                history = Some(HistoryStep {
                    order: fields.next().unwrap().parse().unwrap(),
                    time: fields.next().unwrap().parse().unwrap(),
                    step: fields.next().unwrap().parse().unwrap(),
                    last_step: fields.next().unwrap().parse().unwrap(),
                });
            }
            "value" => {
                let k = fields.next().unwrap().parse().unwrap();
                let flag: i32 = fields.next().unwrap().parse().unwrap();
                let time = fields.next().unwrap().parse().unwrap();
                let mut out = [-127.5; 3];
                let result = history
                    .unwrap()
                    .derivative(time, k, &columns, 4, &mut out[..2]);
                let expected = match flag {
                    0 => Ok(()),
                    -1 => Err(HistoryError::DerivativeOrder),
                    -2 => Err(HistoryError::TimeOutsideStep),
                    other => panic!("bad native IFLAG {other}"),
                };
                assert_eq!(result, expected, "{line}");
                status_counts[(-flag) as usize] += 1;
                for value in out {
                    let want: f64 = fields.next().unwrap().parse().unwrap();
                    if flag != 0 || want == -127.5 {
                        assert_eq!(value, want, "{line}");
                    } else {
                        assert!(value.is_finite(), "{line}");
                        worst = worst.max((value - want).abs() / want.abs().max(1.));
                    }
                }
            }
            other => panic!("unknown record {other}"),
        }
        assert!(fields.next().is_none());
    }
    eprintln!(
        "coefficients={coefficient_count} flags={status_counts:?} max_scaled_error={worst:e}"
    );
    assert_eq!(coefficient_count, 576);
    assert_eq!(status_counts.iter().sum::<usize>(), 2052);
    assert!(worst < 2e-14);
}

#[test]
fn malformed_native_storage_preserves_output() {
    let step = HistoryStep {
        order: 3,
        time: 1.,
        step: 0.25,
        last_step: 0.25,
    };
    for stride in [1, 2, usize::MAX] {
        let mut out = [12., 34.];
        assert_eq!(
            step.derivative(1., 0, &[0.; 7], stride, &mut out),
            Err(HistoryError::InvalidHistory)
        );
        assert_eq!(out, [12., 34.]);
    }
}
