use grtrans_transfer::odepack::{
    ImplicitMatrix, Lsodi, Method, Options, ResidualError, SolverError, Task,
};
use std::cell::Cell;

#[path = "support/implicit_problem.rs"]
mod implicit_problem;
use implicit_problem::{Problem, N};
#[test]
fn agrees_with_original_mass_matrix_and_dae_solutions() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodi.txt").lines();
    let mut worst: f64 = 0.;
    for dir in [-1., 1.] {
        for initial in 0..3 {
            let p = Problem {
                dir,
                algebraic: initial == 2,
                signal: Cell::new(None),
            };
            let jac =
                |t: f64, y: &[f64; N], s: &[f64; N], m: &mut ImplicitMatrix<N>| p.jac(t, y, s, m);
            for (mi, method) in [(1, Method::Adams), (2, Method::Bdf)] {
                if initial == 2 && mi == 1 {
                    continue;
                }
                for it in [1, 2, 4, 5] {
                    let y = std::array::from_fn(|i| (i + 1) as f64);
                    let options = Options {
                        bandwidth: (it >= 4).then_some((1, 1)),
                        ..Options::default()
                    };
                    let mut solver = Lsodi::new(
                        &p,
                        if it == 1 || it == 4 { Some(&jac) } else { None },
                        0.,
                        y,
                        (initial != 0).then(|| y.map(|x| -dir * x)),
                        dir * 0.04,
                        [1e-7; N],
                        [1e-9; N],
                        options,
                        method,
                    )
                    .unwrap();
                    for (k, t) in [0.04, 0.27, 0.85, 1.5].into_iter().enumerate() {
                        let record: Vec<f64> = rows
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|v| v.parse().unwrap())
                            .collect();
                        assert_eq!(
                            record[..4],
                            [dir, initial as f64, (10 * mi + it) as f64, (k + 1) as f64]
                        );
                        let (time, values) = solver.advance(dir * t, Task::At).unwrap();
                        assert_eq!(time, record[4]);
                        for (x, &v) in values.iter().zip(&record[5..10]) {
                            assert!(x.is_finite());
                            worst = worst.max((x - v).abs());
                        }
                        let stats = solver.solver();
                        let (res, jac) = stats.evaluations();
                        let actual = [stats.steps(), res, jac, stats.last_order(), stats.order()]
                            .map(|x| x as f64);
                        assert_eq!(actual,record[10..],"statistics for direction {dir}, initialization {initial}, method {mi}{it}");
                    }
                }
            }
        }
    }
    assert!(worst < 2e-8, "maximum absolute state error {worst:e}");
    assert!(rows.next().is_none());
}

#[test]
fn requires_consistent_derivative_for_singular_mass_and_handles_residual_returns() {
    let p = Problem {
        dir: 1.,
        algebraic: true,
        signal: Cell::new(None),
    };
    let y = [1., 2., 3., 4., 5.];
    let init = |d| {
        Lsodi::new(
            &p,
            None,
            0.,
            y,
            d,
            0.25,
            [1e-7; N],
            [1e-9; N],
            Options::default(),
            Method::Bdf,
        )
    };
    assert_eq!(init(None).err(), Some(SolverError::SingularMass));
    let mut s = init(Some(y.map(|v| -v))).unwrap();
    p.signal.set(Some(ResidualError::Stop));
    assert_eq!(s.advance(0.25, Task::At), Err(SolverError::ResidualStop));
    assert_eq!(s.solver().time(), 0.);
    p.signal.set(None);
    let (t, _) = s.advance(0.25, Task::At).unwrap();
    assert_eq!(t, 0.25);
    p.signal.set(Some(ResidualError::Retry));
    assert_eq!(s.advance(0.75, Task::At), Err(SolverError::ResidualRetry));
}
