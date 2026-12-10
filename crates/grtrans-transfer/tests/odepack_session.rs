use grtrans_transfer::odepack::{Lsoda, Method, Options, SolverError, System, Task};

struct Problem {
    dir: f64,
    analytic: bool,
}
impl System<2> for Problem {
    fn rhs(&self, _: f64, y: &[f64; 2]) -> [f64; 2] {
        [-self.dir * y[0], self.dir * (-1200. * (y[1] - y[0]) - y[0])]
    }
    fn jacobian(&self, _: f64, _: &[f64; 2]) -> Option<[[f64; 2]; 2]> {
        self.analytic
            .then_some([[-self.dir, 0.], [1199. * self.dir, -1200. * self.dir]])
    }
}
#[test]
fn matches_dense_odepack_tasks_and_derivatives() {
    let fixture = include_str!("../../../reference/fixtures/fortran/odepack_session.txt");
    let mut rows = fixture.lines();
    for dir in [-1., 1.] {
        for jt in [1, 2] {
            let problem = Problem {
                dir,
                analytic: jt == 1,
            };
            for (itask, task) in [
                Task::At,
                Task::Step,
                Task::Mesh,
                Task::AtBefore(dir * 0.9),
                Task::StepBefore(dir * 0.9),
            ]
            .into_iter()
            .enumerate()
            {
                let mut solver = Lsoda::new(
                    &problem,
                    0.,
                    [1., 2.],
                    dir * 0.2,
                    [2e-7, 5e-7],
                    [1e-9, 4e-10],
                    Options {
                        initial_step: dir * 1e-5,
                        max_step: 0.08,
                        max_steps: 5000,
                        bandwidth: None,
                    },
                )
                .unwrap();
                for k in 1..=4 {
                    let r: Vec<f64> = rows
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|x| x.parse().unwrap())
                        .collect();
                    assert_eq!(r[..4], [dir, jt as f64, itask as f64 + 1., k as f64]);
                    let (t, y) = solver
                        .advance(&problem, dir * k as f64 * 0.2, task)
                        .unwrap();
                    let mid = solver.time() - 0.5 * solver.last_step();
                    let d = solver.derivative(mid, 1).unwrap();
                    let second = solver.derivative(mid, solver.order().min(2)).unwrap();
                    let stats = solver.evaluations();
                    let method = |m| if m == Method::Adams { 1. } else { 2. };
                    let ints = [
                        solver.steps() as f64,
                        solver.order() as f64,
                        method(solver.last_method()),
                        stats.0 as f64,
                        stats.1 as f64,
                        solver.last_order() as f64,
                        method(solver.method()),
                    ];
                    assert_eq!(
                        ints,
                        r[11..18],
                        "dir {dir}, JT {jt}, ITASK {}, output {k}",
                        itask + 1
                    );
                    let numeric = [
                        (t, r[4]),
                        (y[0], r[5]),
                        (y[1], r[6]),
                        (mid, r[7]),
                        (d[0], r[8]),
                        (d[1], r[9]),
                        (solver.last_step(), r[10]),
                        (second[0], r[18]),
                        (second[1], r[19]),
                        (solver.last_switch_time(), r[20]),
                    ];
                    for (actual, expected) in numeric {
                        assert!(
                            (actual - expected).abs() <= 5e-8 * (1. + expected.abs()),
                            "{actual} vs {expected} for dir {dir}, JT {jt}, ITASK {}, output {k}",
                            itask + 1
                        );
                    }
                }
            }
        }
    }
    assert!(rows.next().is_none());
}

#[test]
fn resumes_after_a_step_limit_and_restores_a_saved_state() {
    let rhs = |_: f64, y: &[f64; 1]| [-y[0]];
    let mut s = Lsoda::new(
        &rhs,
        0.,
        [1.],
        1.,
        [1e-9],
        [1e-12],
        Options {
            max_steps: 1,
            ..Options::default()
        },
    )
    .unwrap();
    assert_eq!(s.advance(&rhs, 1., Task::At), Err(SolverError::ExcessWork));
    let mut saved = s.clone();
    let mut step = || s.advance(&rhs, 1., Task::Step).unwrap();
    for _ in 0..4 {
        assert_eq!(step(), saved.advance(&rhs, 1., Task::Step).unwrap());
    }
    assert!(saved.derivative(-1., 0).is_err());
    assert!(saved.derivative(saved.time(), saved.order() + 1).is_err());
}

#[test]
fn one_step_with_barrier_stops_at_the_critical_time() {
    for dir in [-1., 1.] {
        let rhs = |_: f64, _: &[f64; 1]| [1.];
        let mut solver = Lsoda::new(
            &rhs,
            0.,
            [1.],
            dir * 0.1,
            [1e-6],
            [1e-8],
            Options::default(),
        )
        .unwrap();
        let barrier = dir * 0.123;
        loop {
            let (time, y) = solver
                .advance(&rhs, dir * 0.1, Task::StepBefore(barrier))
                .unwrap();
            assert!((time - barrier) * dir <= 0.);
            assert!((y[0] - 1. - time).abs() < 1e-12);
            if time == barrier {
                break;
            }
        }
        assert_eq!(
            solver.advance(&rhs, dir, Task::AtBefore(barrier)),
            Err(SolverError::InvalidInput)
        );
    }
}

#[test]
fn optional_step_and_order_limits_match_native_returns() {
    use grtrans_transfer::odepack::{dlsode, Iteration, StepLimits};
    let mut lines = include_str!("../../../reference/fixtures/fortran/ode_step_limits.txt").lines();
    let mut next = || -> Vec<f64> {
        lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect()
    };
    for dir in [-1., 1.] {
        let system = Problem {
            dir,
            analytic: true,
        };
        for driver in 1..=3 {
            for cap in 1..=3usize {
                let opts = Options {
                    initial_step: dir * 1e-5,
                    max_steps: 50000,
                    max_step: 0.1,
                    ..Default::default()
                };
                let (rtol, atol) = ([1e-5, 3e-5], [1e-8; 2]);
                let mut session = if driver == 1 {
                    Lsoda::new(&system, 0., [1., 2.], dir * 0.06, rtol, atol, opts)
                } else {
                    let (method, iteration) = if driver == 2 {
                        (Method::Adams, Iteration::Functional)
                    } else {
                        (Method::Bdf, Iteration::Chord)
                    };
                    dlsode(
                        &system,
                        0.,
                        [1., 2.],
                        dir * 0.06,
                        rtol,
                        atol,
                        opts,
                        method,
                        iteration,
                    )
                }
                .unwrap();
                session
                    .set_step_limits(StepLimits {
                        min_step: 1e-10,
                        adams_order: cap,
                        bdf_order: if driver == 1 { (cap - 1).max(1) } else { cap },
                    })
                    .unwrap();
                for k in 1..=4 {
                    if k == 3 {
                        session
                            .set_tolerances(rtol.map(|v| v * 2.), atol.map(|v| v * 3.))
                            .unwrap();
                    }
                    let (t, y) = session
                        .advance(&system, dir * f64::from(k) * 0.06, Task::At)
                        .unwrap();
                    let r = next();
                    assert_eq!(r[..4], [dir, f64::from(driver), cap as f64, f64::from(k)]);
                    for (&a, &b) in [t, y[0], y[1], session.last_step()].iter().zip(&r[4..8]) {
                        assert!((a - b).abs() < 1e-8, "{driver}/{cap}/{k}: {a} vs {b}");
                    }
                    let (rhs, jac) = session.evaluations();
                    assert_eq!(
                        [
                            session.steps(),
                            rhs,
                            jac,
                            session.last_order(),
                            session.order()
                        ]
                        .map(|v| v as f64),
                        r[8..],
                        "{driver}/{cap}/{k}"
                    );
                }
            }
        }
    }
    let sys = Problem {
        dir: 1.,
        analytic: true,
    };
    for i in 1..=2 {
        let r = next();
        let (rt, at) = if i == 1 {
            (1e-8, 1e-12)
        } else {
            (1e-21, 1e-25)
        };
        let mut session = Lsoda::new(
            &sys,
            0.,
            [1., 2.],
            1.,
            [rt; 2],
            [at; 2],
            Options {
                initial_step: 0.05,
                ..Default::default()
            },
        )
        .unwrap();
        session
            .set_step_limits(StepLimits {
                min_step: 0.05,
                ..Default::default()
            })
            .unwrap();
        let error = session.advance(&sys, 1., Task::At).unwrap_err();
        assert_eq!(session.time(), r[2]);
        if i == 1 {
            assert_eq!(error, SolverError::StepFailed);
            assert_eq!(r[1], -5.);
            assert_eq!(session.evaluations().0 as f64, r[5]);
        } else {
            assert_eq!(error, SolverError::ExcessAccuracy);
            assert_eq!(session.tolerance_scale(), Some(r[3]));
            assert_eq!(r[1], -3.);
        }
    }
    assert!(lines.next().is_none());
}
