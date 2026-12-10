use grtrans_transfer::odepack::{
    dlsode, Iteration, KrylovMethod, KrylovOptions, KrylovSystem, Lsoda, Lsodar, Lsodpk, Method,
    OdeSession, Options, SolverError, System, Task,
};

struct UnitRate;
impl System<1> for UnitRate {
    fn rhs(&self, _: f64, _: &[f64; 1]) -> [f64; 1] {
        [1.]
    }
}
impl KrylovSystem<1> for UnitRate {}

fn check_return(line: &str, out: Result<(f64, [f64; 1]), SolverError>, s: &OdeSession<1>) {
    let row: Vec<f64> = line
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    let (t, y) = if row[5] == -1. {
        assert_eq!(out, Err(SolverError::ExcessWork));
        (s.time(), s.derivative(s.time(), 0).unwrap())
    } else {
        assert_eq!(row[5], 2.);
        out.unwrap()
    };
    assert_eq!(
        [t, y[0], s.last_step(), s.next_step(), s.time()],
        row[6..11],
        "{line}"
    );
    let (rhs, jac) = s.evaluations();
    assert_eq!(
        [
            s.steps(),
            rhs,
            jac,
            s.last_order(),
            s.order(),
            s.time_resolution_warnings()
        ]
        .map(|v| v as f64),
        row[11..],
        "{line}"
    );
}

#[test]
fn continue_when_a_nonzero_step_rounds_to_the_same_time() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/ode_time_resolution.txt").lines();
    let start = 2f64.powi(50);
    for driver in 1..=4 {
        for direction in [-1., 1.] {
            let target = start + direction * 16.;
            for limited in [false, true] {
                let options = Options {
                    initial_step: direction * 2f64.powi(-12),
                    max_step: if limited { 2f64.powi(-12) } else { 0. },
                    max_steps: if limited { 3 } else { 500 },
                    ..Default::default()
                };
                let y = [0.];
                let rt = [1e-7];
                let at = [1e-8];
                let tasks = [Task::Step, Task::Step, Task::Step, Task::At, Task::At];
                match driver {
                    1 | 2 => {
                        let mut s = if driver == 1 {
                            Lsoda::new(&UnitRate, start, y, target, rt, at, options)
                        } else {
                            dlsode(
                                &UnitRate,
                                start,
                                y,
                                target,
                                rt,
                                at,
                                options,
                                Method::Adams,
                                Iteration::Functional,
                            )
                        }
                        .unwrap();
                        for task in tasks {
                            let out = s.advance(&UnitRate, target, task);
                            check_return(lines.next().unwrap(), out, &s);
                        }
                    }
                    3 => {
                        let event = |_: f64, _: &[f64; 1]| [1.];
                        let mut s =
                            Lsodar::new(&UnitRate, &event, start, y, target, rt, at, options)
                                .unwrap();
                        for task in tasks {
                            let out = s
                                .advance(&UnitRate, &event, target, task)
                                .map(|v| (v.time, v.state));
                            check_return(lines.next().unwrap(), out, s.solver());
                        }
                    }
                    _ => {
                        let krylov = KrylovOptions {
                            iteration: KrylovMethod::Functional,
                            ..Default::default()
                        };
                        let mut s = Lsodpk::new(
                            &UnitRate,
                            start,
                            y,
                            target,
                            rt,
                            at,
                            options,
                            Method::Adams,
                            krylov,
                        )
                        .unwrap();
                        for task in tasks {
                            let out = s.advance(target, task);
                            check_return(lines.next().unwrap(), out, s.solver());
                        }
                    }
                }
            }
        }
    }
    assert!(lines.next().is_none());
}
