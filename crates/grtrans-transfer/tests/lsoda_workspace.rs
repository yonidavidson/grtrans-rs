use grtrans_transfer::odepack::{Lsoda, Lsodar, Method, Options, SolverError, StepLimits, Task};

#[test]
fn native_workspace_checks_and_recovery_after_method_switch() {
    let source = include_str!("../../../reference/fixtures/fortran/lsoda_workspace.txt");
    let mut lines = source.lines();
    let mut max_error = 0.0_f64;
    let rhs = |_: f64, y: &[f64; 8]| y.map(|v| -1000. * v);
    let events = |_: f64, _: &[f64; 8]| [1.; 2];
    for driver in 1..=2 {
        for jt in [2, 5] {
            for route in 1..=6 {
                let options = Options {
                    initial_step: 1e-6,
                    max_steps: 10000,
                    bandwidth: (jt == 5).then_some((1, 1)),
                    ..Default::default()
                };
                let mut plain =
                    Lsoda::new(&rhs, 0., [1.; 8], 0.35, [1e-6; 8], [1e-8; 8], options).unwrap();
                let mut event = Lsodar::new(
                    &rhs, &events, 0., [1.; 8], 0.35, [1e-6; 8], [1e-8; 8], options,
                )
                .unwrap();
                let limits = StepLimits {
                    adams_order: 2,
                    ..Default::default()
                };
                plain.set_step_limits(limits).unwrap();
                event.set_step_limits(limits).unwrap();
                for phase in 1..=if route == 6 { 2 } else { 3 } {
                    let line = lines.next().unwrap();
                    let row: Vec<f64> = line
                        .split_whitespace()
                        .map(|v| v.parse().unwrap())
                        .collect();
                    assert_eq!([driver, jt, route, phase].map(f64::from), row[..4]);
                    let expected = row[6] as i32;
                    let (real, integer) = (row[4] as usize, row[5] as usize);
                    let (lengths, resize) = if driver == 1 {
                        (
                            plain.lsoda_work_lengths().unwrap(),
                            if phase == 1 || route != 6 {
                                plain.set_lsoda_work_lengths(real, integer)
                            } else {
                                Ok(())
                            },
                        )
                    } else {
                        (
                            event.lsodar_work_lengths(),
                            if phase == 1 || route != 6 {
                                event.set_lsodar_work_lengths(real, integer)
                            } else {
                                Ok(())
                            },
                        )
                    };
                    assert_eq!(lengths, (row[23] as usize, row[24] as usize));
                    if expected == -3 {
                        assert_eq!(resize, Err(SolverError::InvalidInput));
                        break;
                    }
                    if phase == 2 && route != 6 {
                        assert_eq!(expected, -7);
                        assert_eq!(resize, Err(SolverError::InsufficientWorkspace));
                        let solver = if driver == 1 { &plain } else { event.solver() };
                        assert!((solver.time() - row[8]).abs() < 1e-10);
                        assert_eq!(solver.steps(), row[18] as usize);
                        continue;
                    }
                    resize.unwrap();
                    let target = if phase == 1 { 0.35 } else { 0.6 };
                    let (out, solver) = if driver == 1 {
                        (plain.advance(&rhs, target, Task::At), &plain)
                    } else {
                        (
                            event
                                .advance(&rhs, &events, target, Task::At)
                                .map(|v| (v.time, v.state)),
                            event.solver(),
                        )
                    };
                    let (time, values) = if expected == -7 {
                        assert_eq!(out, Err(SolverError::InsufficientWorkspace));
                        (solver.time(), solver.derivative(solver.time(), 0).unwrap())
                    } else {
                        assert_eq!(expected, 2);
                        out.unwrap()
                    };
                    for (got, want) in [time]
                        .into_iter()
                        .chain(values)
                        .chain([solver.time()])
                        .zip(&row[8..18])
                    {
                        max_error = max_error.max((got - want).abs());
                        assert!((got - want).abs() < 1e-10, "{line}: {got} vs {want}");
                    }
                    let (rhs_calls, jac_calls) = solver.evaluations();
                    assert_eq!(
                        [
                            solver.steps(),
                            rhs_calls,
                            jac_calls,
                            solver.last_order(),
                            solver.order()
                        ]
                        .map(|v| v as f64),
                        row[18..23],
                        "{line}"
                    );
                    let method_id = |m| if m == Method::Adams { 1. } else { 2. };
                    assert_eq!(
                        [method_id(solver.last_method()), method_id(solver.method())],
                        row[25..],
                        "{line}"
                    );
                }
            }
        }
    }
    assert!(lines.next().is_none());
    eprintln!("largest absolute state or mesh-time difference {max_error:e}");
}
