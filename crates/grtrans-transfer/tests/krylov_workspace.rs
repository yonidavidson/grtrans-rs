use grtrans_transfer::odepack::{
    KrylovMethod, KrylovOptions, KrylovSystem, Lsodkr, Lsodpk, Method, Options,
    PreconditionerError, Preconditioning, SolveSide, SolverError, StepLimits, System, Task,
};

struct Diagonal;

impl System<4> for Diagonal {
    fn rhs(&self, _: f64, y: &[f64; 4]) -> [f64; 4] {
        std::array::from_fn(|i| -((i + 1) as f64) * y[i])
    }
}
impl KrylovSystem<4> for Diagonal {
    fn precondition(
        &self,
        _: f64,
        _: &[f64; 4],
        _: &[f64; 4],
        hl: f64,
        _: SolveSide,
        b: &mut [f64; 4],
    ) -> Result<(), PreconditionerError> {
        for (i, entry) in b.iter_mut().enumerate() {
            *entry /= 1. + hl * (i + 1) as f64;
        }
        Ok(())
    }
}

#[test]
fn native_krylov_work_array_lengths() {
    let data = include_str!("../../../reference/fixtures/fortran/krylov_workspace.txt");
    assert_eq!(data.lines().count(), 192);
    let mut worst = 0_f64;
    let mut rejected = 0;
    for line in data.lines() {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let mf = v[1] as usize;
        let mode = v[2] as usize;
        let method = if mf < 20 { Method::Adams } else { Method::Bdf };
        let krylov = KrylovOptions {
            iteration: match mf % 10 {
                0 => KrylovMethod::Functional,
                1 => KrylovMethod::Iom,
                2 => KrylovMethod::Gmres,
                3 => KrylovMethod::Cg,
                4 => KrylovMethod::ScaledCg,
                9 => KrylovMethod::User,
                _ => panic!("bad method {mf}"),
            },
            preconditioning: Preconditioning::Left,
            max_dimension: 3 * mode,
            orthogonalization_window: mode,
            ..Default::default()
        };
        let options = Options {
            initial_step: 0.001,
            ..Default::default()
        };
        let limits = StepLimits {
            adams_order: 3 * mode,
            bdf_order: 3 * mode,
            ..Default::default()
        };
        let preconditioner = (11 * mode, 5 * mode);
        let (lr, li) = (v[4] as usize, v[5] as usize);
        let needed = (v[7] as usize, v[8] as usize);
        let output = if v[0] == 1. {
            let mut s = Lsodpk::new(
                &Diagonal, 0., [1.; 4], 0.1, [1e-7; 4], [1e-10; 4], options, method, krylov,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            assert_eq!(s.work_lengths(preconditioner).unwrap(), needed);
            s.set_work_lengths(lr, li, preconditioner)
                .and_then(|_| s.advance(0.1, Task::At))
        } else {
            let events = |t: f64, _: &[f64; 4]| [t - 1., t + 1.];
            let mut s = Lsodkr::new(
                &Diagonal, &events, 0., [1.; 4], 0.1, [1e-7; 4], [1e-10; 4], options, method,
                krylov,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            assert_eq!(s.work_lengths(preconditioner).unwrap(), needed);
            s.set_work_lengths(lr, li, preconditioner).and_then(|_| {
                s.advance(&events, 0.1, Task::At)
                    .map(|out| (out.time, out.state))
            })
        };
        let (t, y) = if v[6] == -3. {
            assert_eq!(output, Err(SolverError::InvalidInput));
            rejected += 1;
            (0., [1.; 4])
        } else {
            assert_eq!(v[6], 2.);
            output.unwrap()
        };
        assert_eq!(t, v[9]);
        for (value, expected) in y.iter().zip(&v[10..]) {
            let error = (value - expected).abs();
            assert!(error < 2e-10, "{line}: {value} vs {expected}");
            worst = worst.max(error);
        }
    }
    assert_eq!(rejected, 96);
    eprintln!("largest Krylov state difference {worst:e}");
}

#[test]
fn changing_event_count_rechecks_the_budget() {
    let event = |t: f64, _: &[f64; 4]| [t - 0.05];
    let mut s = Lsodkr::new(
        &Diagonal,
        &event,
        0.,
        [1.; 4],
        0.1,
        [1e-7; 4],
        [1e-10; 4],
        Options::default(),
        Method::Bdf,
        KrylovOptions::default(),
    )
    .unwrap();
    let (lr, li) = s.work_lengths((0, 0)).unwrap();
    assert_eq!(
        s.work_lengths((usize::MAX, 0)),
        Err(SolverError::InvalidInput)
    );
    s.set_work_lengths(lr, li, (0, 0)).unwrap();
    assert_eq!(s.advance(&event, 0.1, Task::At).unwrap().roots, [true]);
    assert!(matches!(
        s.with_event_count::<2>(),
        Err(SolverError::InvalidInput)
    ));
    s.set_work_lengths(lr + 3, li, (0, 0)).unwrap();
    let mut two = s.with_event_count::<2>().unwrap();
    let second = |t: f64, _: &[f64; 4]| [t - 0.05, t - 0.075];
    let out = two.advance(&second, 0.1, Task::At).unwrap();
    assert_eq!(out.roots, [false, true]);
    assert!((out.time - 0.075).abs() < 1e-12);
}
