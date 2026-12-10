use grtrans_transfer::odepack::{
    dlsode, ImplicitMatrix, ImplicitSystem, Iteration, KrylovMethod, KrylovOptions, KrylovSystem,
    Lsoda, Lsodi, Lsodpk, Method, OdeSession, Options, ResidualError, ResidualPurpose, SolverError,
    StepFailure, StepLimits, System, Task,
};

struct Problem {
    scale: [f64; 3],
    linear: bool,
}

impl System<3> for Problem {
    fn rhs(&self, t: f64, y: &[f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| self.scale[i] * if self.linear { y[i] } else { t })
    }
    fn jacobian(&self, _: f64, _: &[f64; 3]) -> Option<[[f64; 3]; 3]> {
        Some([[0.; 3]; 3])
    }
}
impl KrylovSystem<3> for Problem {}
impl ImplicitSystem<3> for Problem {
    fn residual(
        &self,
        t: f64,
        y: &[f64; 3],
        s: &[f64; 3],
        _: ResidualPurpose,
    ) -> Result<[f64; 3], ResidualError> {
        let rhs = self.rhs(t, y);
        Ok(std::array::from_fn(|i| rhs[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &[f64; 3], m: &mut ImplicitMatrix<3>) {
        for i in 0..3 {
            m.add(i, i, 1.);
        }
    }
}

#[test]
fn native_failure_status_component_and_counts() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/ode_failure_component.txt").lines();
    while let Some(line) = lines.next() {
        let row: Vec<i32> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let [dir, driver, mode, turn, istate, imxer, nfe, nje] = row[..] else {
            panic!("invalid record")
        };
        let dt = f64::from(dir);
        let options = Options {
            initial_step: 0.1 * dt,
            ..Default::default()
        };
        let limits = StepLimits {
            min_step: 0.1,
            ..Default::default()
        };
        let problem = Problem {
            linear: mode == 1,
            scale: std::array::from_fn(|i| {
                if turn == 4 {
                    100.
                } else {
                    10f64.powi((i as i32 + 1 + turn) % 3)
                }
            }),
        };
        let y = [1.; 3];
        let rt = [0.; 3];
        let at = if turn == 3 {
            [1e-10, 1e-5, 1e-8]
        } else {
            [1e-8; 3]
        };
        let verify = |state: &OdeSession<3>| {
            let component = imxer as usize;
            let want = if istate == -4 {
                StepFailure::ErrorTest { component }
            } else {
                assert_eq!(istate, -5);
                StepFailure::Convergence {
                    component: Some(component),
                }
            };
            assert_eq!(state.step_failure(), Some(want), "{line}");
            assert_eq!(state.evaluations(), (nfe as usize, nje as usize), "{line}");
            assert_eq!(state.time(), 0.);
        };
        match driver {
            1..=3 => {
                let mut session = match driver {
                    1 => Lsoda::new(&problem, 0., y, dt, rt, at, options),
                    2 => dlsode(
                        &problem,
                        0.,
                        y,
                        dt,
                        rt,
                        at,
                        options,
                        Method::Adams,
                        Iteration::Functional,
                    ),
                    _ => dlsode(
                        &problem,
                        0.,
                        y,
                        dt,
                        rt,
                        at,
                        options,
                        Method::Bdf,
                        Iteration::Chord,
                    ),
                }
                .unwrap();
                session.set_step_limits(limits).unwrap();
                assert_eq!(
                    session.advance(&problem, dt, Task::At),
                    Err(SolverError::StepFailed)
                );
                verify(&session);
            }
            4 => {
                let krylov = KrylovOptions {
                    iteration: KrylovMethod::Functional,
                    ..Default::default()
                };
                let mut session =
                    Lsodpk::new(&problem, 0., y, dt, rt, at, options, Method::Adams, krylov)
                        .unwrap();
                session.set_step_limits(limits).unwrap();
                assert_eq!(session.advance(dt, Task::At), Err(SolverError::StepFailed));
                verify(session.solver());
            }
            5 => {
                let rhs = problem.rhs(0., &y);
                let initial = std::array::from_fn(|i| rhs[i] + [0.01, -0.02, 0.03][i]);
                let jac = |_: f64, _: &[f64; 3], _: &[f64; 3], _: &mut ImplicitMatrix<3>| {};
                let mut session = Lsodi::new(
                    &problem,
                    Some(&jac),
                    0.,
                    y,
                    Some(initial),
                    dt,
                    rt,
                    at,
                    options,
                    Method::Bdf,
                )
                .unwrap();
                session.set_step_limits(limits).unwrap();
                assert_eq!(session.advance(dt, Task::At), Err(SolverError::StepFailed));
                verify(session.solver());
                let values = lines
                    .next()
                    .unwrap()
                    .strip_prefix("residual")
                    .unwrap()
                    .split_whitespace();
                for (v, w) in session.final_residual().unwrap().iter().zip(values) {
                    assert!((v - w.parse::<f64>().unwrap()).abs() < 1e-13, "{line}");
                }
            }
            _ => unreachable!(),
        }
    }
}
