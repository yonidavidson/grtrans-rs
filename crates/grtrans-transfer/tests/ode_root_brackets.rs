use grtrans_transfer::odepack::{RootAction, RootSearch, SolverError};

fn values(kind: usize, z: f64) -> [f64; 3] {
    match kind {
        0 => [1. + z * z, 3., 2. - z],
        1 => [z - 1., 2. * z - 2., 3.],
        2 => [z - 0.25, 2. * (z - 0.25), z - 1.],
        3 => [z.powi(5) - 0.1, z * z - 0.09, z - 0.7],
        4 => [z - 0.75, z.powi(3) - 0.25, 1.],
        5 => [1. - (1. - z).powi(6) - 0.8, z - 0.95, z - 0.99],
        6 => [z - 0.001, 1., 2.],
        7 => [z - 0.999, z - 0.9995, 1.],
        8 => [(z - 0.5).powi(3), z - 0.51, z - 0.5],
        9 => [z * z * z - 0.015625, z - 0.25, z - 0.85],
        _ => unreachable!(),
    }
}

#[test]
fn native_reverse_communication_matches_each_trial_and_both_bracket_ends() {
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_root_brackets.txt");
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let parse = |s: &str| {
            s.split_whitespace()
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let args = parse(lines.next().unwrap());
        let [kind, dir, hmin, left, right, gl1, gl2, gl3, gr1, gr2, gr3] = args[..] else {
            panic!("invalid case")
        };
        let mut search =
            RootSearch::new(left, right, [gl1, gl2, gl3], [gr1, gr2, gr3], hmin).unwrap();
        let close = |v: f64, r: f64| {
            assert!(
                (v - r).abs() <= 2e-14 * r.abs().max(1.),
                "case {kind}/{dir}: {v:e} versus {r:e}"
            )
        };
        loop {
            let step = parse(lines.next().unwrap().strip_prefix("step ").unwrap());
            let (left, gl) = search.left();
            let (right, gr) = search.right();
            for (v, &r) in [left, right].iter().chain(gl).chain(gr).zip(&step[2..]) {
                close(*v, r);
            }
            let (flag, x, roots) = match search.action() {
                RootAction::Evaluate(x) => (1, x, [false; 3]),
                RootAction::Located(roots) => (2, right, roots),
                RootAction::AtEndpoint(roots) => (3, right, roots),
                RootAction::NoRoot => (4, right, [false; 3]),
            };
            assert_eq!(flag, step[0] as i32, "case {kind}/{dir}");
            close(x, step[1]);
            if flag == 1 {
                search.supply(values(kind as usize, dir * x)).unwrap();
            } else {
                let result = parse(lines.next().unwrap().strip_prefix("result ").unwrap());
                for i in 0..3 {
                    assert_eq!(roots[i], result[i] != 0.);
                    close(gr[i], result[i + 3]);
                }
                break;
            }
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn invalid_event_values_do_not_consume_the_trial() {
    let mut search = RootSearch::new(0., 1., [-1.], [1.], 1e-8).unwrap();
    assert_eq!(search.supply([f64::NAN]), Err(SolverError::EventFunction));
    assert_eq!(search.action(), RootAction::Evaluate(0.5));
    search.supply([0.]).unwrap();
    assert_eq!(search.action(), RootAction::Located([true]));
    assert_eq!(search.supply([1.]), Err(SolverError::InvalidInput));
}

#[test]
fn overflowing_secant_product_requests_a_finite_interior_point() {
    let mut search = RootSearch::new(1e200, 2e200, [-4e200], [4e200], 1e185).unwrap();
    assert_eq!(search.action(), RootAction::Evaluate(1.5e200));
    search.supply([0.]).unwrap();
    assert_eq!(search.action(), RootAction::Located([true]));
}
