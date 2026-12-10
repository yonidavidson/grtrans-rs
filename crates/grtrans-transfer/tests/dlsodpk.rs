use grtrans_transfer::odepack::{
    KrylovMethod, KrylovOptions, Lsodpk, Method, Options, Preconditioning, Task,
};
#[path = "support/krylov_problem.rs"]
mod krylov_problem;
use krylov_problem::{Problem, N};
#[test]
fn compares_all_dlsodpk_methods_and_sides() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodpk.txt").lines();
    let mut worst = 0_f64;
    for dir in [-1., 1.] {
        let p = Problem(dir);
        for (m, method) in [(1, Method::Adams), (2, Method::Bdf)] {
            for (it, iteration) in [
                (0, KrylovMethod::Functional),
                (1, KrylovMethod::Iom),
                (2, KrylovMethod::Gmres),
                (3, KrylovMethod::Cg),
                (4, KrylovMethod::ScaledCg),
                (9, KrylovMethod::User),
            ] {
                for (i, side) in [
                    Preconditioning::None,
                    Preconditioning::Left,
                    Preconditioning::Right,
                    Preconditioning::Both,
                ]
                .into_iter()
                .enumerate()
                {
                    if (it == 0 || it == 9) && i != 0 || (it == 3 || it == 4) && i > 1 {
                        continue;
                    }
                    let mf = m * 10 + it;
                    let opts = KrylovOptions {
                        iteration,
                        preconditioning: side,
                        setup: i > 0,
                        max_dimension: 4,
                        orthogonalization_window: 2,
                        ..KrylovOptions::default()
                    };
                    let mut s = Lsodpk::new(
                        &p,
                        0.,
                        [1., 2., 1.5, 0.75],
                        dir * 0.05,
                        [1e-6; N],
                        [1e-8; N],
                        Options::default(),
                        method,
                        opts,
                    )
                    .unwrap();
                    for (k, t) in [0.05, 0.4, 1.6].into_iter().enumerate() {
                        let r: Vec<_> = rows
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|v| v.parse::<f64>().unwrap())
                            .collect();
                        assert_eq!(r[..4], [dir, mf as f64, i as f64, (k + 1) as f64]);
                        let (time, y) = s.advance(dir * t, Task::At).unwrap();
                        assert_eq!(time, r[4]);
                        let err = y
                            .iter()
                            .zip(&r[5..])
                            .fold(0_f64, |err, (v, r)| err.max((v - r).abs()));
                        assert!(y.iter().all(|v| v.is_finite()));
                        worst = worst.max(err);
                        let st = s.solver();
                        let (rhs, jac) = st.evaluations();
                        let stats = s.statistics();
                        let counts = [
                            st.steps(),
                            rhs,
                            jac,
                            st.last_order(),
                            st.order(),
                            stats.nonlinear_iterations,
                            stats.linear_iterations,
                            stats.preconditioner_solves,
                            stats.nonlinear_failures,
                            stats.linear_failures,
                        ]
                        .map(|v| v as f64);
                        assert_eq!(counts,r[9..],"counters at direction {dir}, MF={mf}, preconditioning side {i}, return {}",k+1);
                    }
                }
            }
        }
    }
    assert!(worst < 1e-8, "maximum absolute error {worst:e}");
    assert!(rows.next().is_none());
}
