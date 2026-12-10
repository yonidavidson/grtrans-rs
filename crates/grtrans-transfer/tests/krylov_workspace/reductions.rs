use super::{
    Diagonal, KrylovMethod, KrylovOptions, Lsodkr, Lsodpk, Method, Options, Preconditioning,
    StepLimits, Task,
};

enum Session<'a, const N: usize> {
    Pk(Lsodpk<'a, N>),
    Kr(Lsodkr<'a, N, 2>),
}
fn events<const N: usize>(t: f64, _: &[f64; N]) -> [f64; 2] {
    [t.abs() - 0.045, t.abs() - 0.145]
}
fn controls(method: KrylovMethod, stiff: bool) -> KrylovOptions {
    KrylovOptions {
        iteration: method,
        preconditioning: Preconditioning::Left,
        setup: stiff,
        ..Default::default()
    }
}
impl<'a, const N: usize> Session<'a, N> {
    fn reduce<const M: usize>(
        &self,
        problem: &'a Diagonal,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: StepLimits,
    ) -> Session<'a, M> {
        match self {
            Self::Pk(s) => Session::Pk(s.reduce(problem, method, krylov, options, limits).unwrap()),
            Self::Kr(s) => Session::Kr(s.reduce(problem, method, krylov, options, limits).unwrap()),
        }
    }
    fn compare(&mut self, rows: &[Vec<f64>]) -> f64 {
        let mut max = 0_f64;
        for row in rows {
            let target = row[10];
            let (time, y, flags, base, stats, words, ng, func, fresh) = match self {
                Self::Pk(s) => {
                    let (t, y) = s.advance(target, Task::At).unwrap();
                    (
                        t,
                        y,
                        [false; 2],
                        s.solver(),
                        s.statistics(),
                        s.work_lengths((11, 5)).unwrap(),
                        0,
                        0,
                        0,
                    )
                }
                Self::Kr(s) => {
                    let result = s.advance(&events, target, Task::At).unwrap();
                    let (func, fresh) = s.corrector_statistics();
                    (
                        result.time,
                        result.state,
                        result.roots,
                        s.solver(),
                        s.statistics(),
                        s.work_lengths((11, 5)).unwrap(),
                        s.event_evaluations(),
                        func,
                        fresh,
                    )
                }
            };
            assert_eq!(N, row[5] as usize);
            assert_eq!(flags.map(|b| if b { 1. } else { 0. }), row[8..10]);
            assert_eq!(if flags.contains(&true) { 3. } else { 2. }, row[7]);
            for (actual, &expected) in [time]
                .into_iter()
                .chain(y)
                .chain([base.last_step(), base.next_step(), base.time()])
                .zip(row[11..12 + N].iter().chain(&row[16..19]))
            {
                let diff = (actual - expected).abs();
                assert!(diff < 2e-8, "{row:?}: {actual} vs {expected}");
                max = max.max(diff);
            }
            let (rhs, jac) = base.evaluations();
            let counters = [
                ng,
                base.steps(),
                rhs,
                jac,
                base.last_order(),
                base.order(),
                words.0,
                words.1,
                stats.nonlinear_iterations,
                stats.linear_iterations,
                stats.preconditioner_solves,
                stats.nonlinear_failures,
                stats.linear_failures,
                func,
                fresh,
            ];
            assert_eq!(counters.map(|v| v as f64), row[19..], "{row:?}");
        }
        max
    }
}
#[test]
fn retain_krylov_history_counters_and_roots_after_two_reductions() {
    let rows: Vec<Vec<f64>> =
        include_str!("../../../../reference/fixtures/fortran/krylov_reductions.txt")
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect()
            })
            .collect();
    assert_eq!(rows.len(), 48);
    let mut max = 0_f64;
    for case in rows.as_chunks::<6>().0 {
        let dir = case[0][1];
        let stiff = case[0][2] == 1.;
        let problem = if stiff {
            Diagonal::Relaxation(dir)
        } else {
            Diagonal::Decay
        };
        let options = Options {
            initial_step: dir * 0.001,
            max_steps: 5000,
            ..Default::default()
        };
        let limits = StepLimits {
            adams_order: 3,
            bdf_order: 3,
            ..Default::default()
        };
        let gmres = controls(KrylovMethod::Gmres, stiff);
        let initial_target = case[0][10];
        let mut four = if case[0][0] == 1. {
            let mut s = Lsodpk::new(
                &problem,
                0.,
                [1.; 4],
                initial_target,
                [1e-7; 4],
                [1e-10; 4],
                options,
                Method::Bdf,
                gmres,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            s.set_work_lengths(512, 128, (11, 5)).unwrap();
            Session::Pk(s)
        } else {
            let mut s = Lsodkr::new(
                &problem,
                &events,
                0.,
                [1.; 4],
                initial_target,
                [1e-7; 4],
                [1e-10; 4],
                options,
                Method::Bdf,
                gmres,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            s.set_work_lengths(512, 128, (11, 5)).unwrap();
            Session::Kr(s)
        };
        max = max.max(four.compare(&case[..2]));
        let mut three = four.reduce::<3>(
            &problem,
            Method::Adams,
            controls(KrylovMethod::Iom, stiff),
            options,
            limits,
        );
        max = max.max(three.compare(&case[2..4]));
        let mut one = three.reduce::<1>(
            &problem,
            Method::Bdf,
            controls(KrylovMethod::User, stiff),
            options,
            limits,
        );
        max = max.max(one.compare(&case[4..]));
    }
    eprintln!("maximum reduced Krylov session difference {max:e}");
}

#[test]
fn reduced_session_retains_workspace_budget_and_initial_history_width() {
    use grtrans_transfer::odepack::SolverError;
    let func = controls(KrylovMethod::Functional, false);
    let options = Options::default();
    let limits = StepLimits {
        bdf_order: 2,
        ..Default::default()
    };
    let mut s = Lsodpk::new(
        &Diagonal::Decay,
        0.,
        [1.; 4],
        0.1,
        [1e-7; 4],
        [1e-10; 4],
        options,
        Method::Bdf,
        func,
    )
    .unwrap();
    s.set_step_limits(limits).unwrap();
    let initial = s.work_lengths((0, 0)).unwrap();
    s.set_work_lengths(initial.0, initial.1, (0, 0)).unwrap();
    assert!(matches!(
        s.reduce::<3>(&Diagonal::Decay, Method::Bdf, func, options, limits),
        Err(SolverError::InvalidInput)
    ));
    s.advance(0.1, Task::At).unwrap();
    assert!(matches!(
        s.reduce::<3>(
            &Diagonal::Decay,
            Method::Bdf,
            controls(KrylovMethod::Gmres, false),
            options,
            limits
        ),
        Err(SolverError::InvalidInput)
    ));
    let mut smaller = s
        .reduce::<3>(&Diagonal::Decay, Method::Bdf, func, options, limits)
        .unwrap();
    assert_eq!(
        smaller.work_lengths((0, 0)).unwrap(),
        (initial.0 - 3, initial.1)
    );
    smaller.advance(0.2, Task::At).unwrap();
    assert_eq!(
        smaller.reconfigure(
            Method::Bdf,
            controls(KrylovMethod::Gmres, false),
            options,
            limits
        ),
        Err(SolverError::InvalidInput)
    );
    assert_eq!(s.work_lengths((0, 0)).unwrap(), initial);
}
