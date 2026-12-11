use grtrans_transfer::odepack::{dlhin, SolverError};

fn close(actual: f64, expected: f64, case: &str) {
    assert!(
        (actual - expected).abs() <= 3e-13 * expected.abs(),
        "{case}: {actual:e} versus {expected:e}"
    );
}

#[test]
fn initial_step_and_rhs_trials_match_dlhin() {
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_initial_step.txt");
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let label = lines.next().unwrap();
        let fields: Vec<_> = label.split_whitespace().collect();
        let mode: usize = fields[0].parse().unwrap();
        let itol: usize = fields[2].parse().unwrap();
        let args: Vec<f64> = fields[3..].iter().map(|f| f.parse().unwrap()).collect();
        let [start, target, roundoff, y1, y2, d1, d2, w1, w2, a1, a2] = args[..] else {
            panic!("invalid case")
        };
        let atol = [a1, a2];
        let mut calls = 0;
        let mut f = |t: f64, y: &[f64; 2]| {
            let mut entry = lines.next().unwrap().split_whitespace();
            assert_eq!(entry.next(), Some("trial"));
            for actual in [t, y[0], y[1]] {
                close(actual, entry.next().unwrap().parse().unwrap(), label);
            }
            calls += 1;
            let dt = t - start;
            match mode {
                0 => [1., -2.],
                1 => [2. * y[1] + dt, -3. * y[0]],
                2 => [1. + 1e8 * dt * dt, -2. + 1e6 * dt],
                3 => [1. + 1e7 * dt.abs().sqrt(), 1. - 1e6 * dt],
                4 => [1e12 * y[1], -1e12 * y[0]],
                _ => unreachable!(),
            }
        };
        let result = dlhin(
            &mut f,
            start,
            &[y1, y2],
            &[d1, d2],
            target,
            roundoff,
            &atol[..if itol == 2 || itol == 4 { 2 } else { 1 }],
            &[w1, w2],
        );
        let mut entry = lines.next().unwrap().split_whitespace();
        assert_eq!(entry.next(), Some("result"));
        let flag: i32 = entry.next().unwrap().parse().unwrap();
        let iterations: usize = entry.next().unwrap().parse().unwrap();
        assert_eq!(calls, iterations, "{label}");
        if flag == -1 {
            assert_eq!(result, Err(SolverError::InvalidInput), "{label}");
        } else {
            assert_eq!(flag, 0);
            let (h, count) = result.unwrap();
            assert_eq!(count, iterations, "{label}");
            close(h, entry.next().unwrap().parse().unwrap(), label);
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn malformed_controls_do_not_evaluate_the_rhs() {
    for (roundoff, atol, weight) in [
        (0., &[0.1][..], 1.),
        (f64::NAN, &[0.1], 1.),
        (1e-8, &[], 1.),
        (1e-8, &[-1.], 1.),
        (1e-8, &[0.1], 0.),
    ] {
        let result = dlhin(
            |_, _| panic!("unexpected RHS call"),
            0.,
            &[1.],
            &[1.],
            1.,
            roundoff,
            atol,
            &[weight],
        );
        assert_eq!(result, Err(SolverError::InvalidInput));
    }
}
