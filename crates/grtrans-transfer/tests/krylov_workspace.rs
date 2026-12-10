use grtrans_transfer::odepack::{
    KrylovMethod, KrylovOptions, KrylovSystem, Lsodkr, Lsodpk, Method, Options,
    PreconditionerError, Preconditioning, SolveSide, SolverError, StepLimits, System, Task,
};

enum Diagonal {
    Decay,
    Relaxation(f64),
}

impl<const N: usize> System<N> for Diagonal {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            let k = (i + 1) as f64;
            match self {
                Self::Decay => -k * y[i],
                Self::Relaxation(dir) => {
                    let p = k / (1. + dir * t);
                    dir * (150. * k * (p - y[i]) - p / (1. + dir * t))
                }
            }
        })
    }
}
impl<const N: usize> KrylovSystem<N> for Diagonal {
    fn precondition(
        &self,
        _: f64,
        _: &[f64; N],
        _: &[f64; N],
        hl: f64,
        _: SolveSide,
        b: &mut [f64; N],
    ) -> Result<(), PreconditionerError> {
        for (i, entry) in b.iter_mut().enumerate() {
            let k = (i + 1) as f64;
            *entry /= match self {
                Self::Decay => 1. + hl * k,
                Self::Relaxation(dir) => 1. + hl * 150. * k * dir,
            };
        }
        Ok(())
    }
}

#[path = "krylov_workspace/reductions.rs"]
mod reductions;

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
                &Diagonal::Decay,
                0.,
                [1.; 4],
                0.1,
                [1e-7; 4],
                [1e-10; 4],
                options,
                method,
                krylov,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            assert_eq!(s.work_lengths(preconditioner).unwrap(), needed);
            s.set_work_lengths(lr, li, preconditioner)
                .and_then(|_| s.advance(0.1, Task::At))
        } else {
            let events = |t: f64, _: &[f64; 4]| [t - 1., t + 1.];
            let mut s = Lsodkr::new(
                &Diagonal::Decay,
                &events,
                0.,
                [1.; 4],
                0.1,
                [1e-7; 4],
                [1e-10; 4],
                options,
                method,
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
        &Diagonal::Decay,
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

#[test]
fn change_krylov_method_corrector_and_order_on_continuation() {
    compare_changes(
        include_str!("../../../reference/fixtures/fortran/krylov_changes.txt"),
        false,
    );
    compare_changes(
        include_str!("../../../reference/fixtures/fortran/krylov_stiff_changes.txt"),
        true,
    );
}

fn compare_changes(fixture: &str, stiff: bool) {
    let forward = Diagonal::Relaxation(1.);
    let backward = Diagonal::Relaxation(-1.);
    let events = |t: f64, _: &[f64; 4]| [t - 1.5, t + 1.5];
    let mut pk = None;
    let mut kr = None;
    let mut max = 0_f64;
    assert_eq!(fixture.lines().count(), 84);
    // The pinned DLSODKR can keep Newton active after MITER becomes zero.
    // Four stiff returns have a separate native comparison that clears NEWT.
    let mut corrections = std::collections::BTreeMap::new();
    if stiff {
        for row in
            include_str!("../../../reference/fixtures/fortran/krylov_functional_change.txt").lines()
        {
            let (number, rest) = row.split_once(' ').unwrap();
            corrections.insert(number.parse::<usize>().unwrap(), rest);
        }
        assert_eq!(corrections.len(), 4);
    }
    for (i, original) in fixture.lines().enumerate() {
        let line = corrections.remove(&(i + 1)).unwrap_or(original);
        if line != original {
            assert!(line
                .split_whitespace()
                .take(10)
                .eq(original.split_whitespace().take(10)));
        }
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let dir = v[1];
        let system = if !stiff {
            &Diagonal::Decay
        } else if dir > 0. {
            &forward
        } else {
            &backward
        };
        let phase = v[2] as usize;
        let entry = v[3] as usize;
        let mf = v[4] as usize;
        let method = if mf < 20 { Method::Adams } else { Method::Bdf };
        let choice = KrylovOptions {
            iteration: match mf % 10 {
                0 => KrylovMethod::Functional,
                1 => KrylovMethod::Iom,
                2 => KrylovMethod::Gmres,
                3 => KrylovMethod::Cg,
                4 => KrylovMethod::ScaledCg,
                9 => KrylovMethod::User,
                _ => unreachable!(),
            },
            preconditioning: if matches!(mf % 10, 1 | 2) {
                [
                    Preconditioning::Left,
                    Preconditioning::Right,
                    Preconditioning::Both,
                ][phase % 3]
            } else {
                Preconditioning::Left
            },
            setup: stiff,
            max_dimension: v[6] as usize,
            orthogonalization_window: v[7] as usize,
            ..Default::default()
        };
        let options = Options {
            initial_step: dir * 0.001,
            max_step: 0.12 / phase as f64,
            max_steps: 5000,
            ..Default::default()
        };
        let limits = StepLimits {
            adams_order: v[5] as usize,
            bdf_order: v[5] as usize,
            ..Default::default()
        };
        let t = v[9];
        let task = if v[8] == 4. {
            Task::AtBefore(t)
        } else {
            Task::At
        };
        let (time, y, solver, statistics, ng, func, fresh, words) = if v[0] == 1. {
            if phase == 1 && entry == 1 {
                let mut s = Lsodpk::new(
                    system, 0., [1.; 4], t, [1e-7; 4], [1e-10; 4], options, method, choice,
                )
                .unwrap();
                s.set_step_limits(limits).unwrap();
                s.set_work_lengths(512, 128, (11, 5)).unwrap();
                pk = Some(s);
            } else if entry == 1 {
                pk.as_mut()
                    .unwrap()
                    .reconfigure(method, choice, options, limits)
                    .unwrap();
            }
            let s = pk.as_mut().unwrap();
            let lengths = s.work_lengths((11, 5)).unwrap();
            let (time, y) = s.advance(t, task).unwrap();
            (time, y, s.solver(), s.statistics(), 0, 0, 0, lengths)
        } else {
            if phase == 1 && entry == 1 {
                let mut s = Lsodkr::new(
                    system, &events, 0., [1.; 4], t, [1e-7; 4], [1e-10; 4], options, method, choice,
                )
                .unwrap();
                s.set_step_limits(limits).unwrap();
                s.set_work_lengths(512, 128, (11, 5)).unwrap();
                kr = Some(s);
            } else if entry == 1 {
                kr.as_mut()
                    .unwrap()
                    .reconfigure(method, choice, options, limits)
                    .unwrap();
            }
            let s = kr.as_mut().unwrap();
            let lengths = s.work_lengths((11, 5)).unwrap();
            let result = s.advance(&events, t, task).unwrap();
            assert_eq!(result.roots, [false; 2]);
            let (func, fresh) = s.corrector_statistics();
            (
                result.time,
                result.state,
                s.solver(),
                s.statistics(),
                s.event_evaluations(),
                func,
                fresh,
                lengths,
            )
        };
        assert_eq!(time, t);
        for (actual, &expected) in y
            .into_iter()
            .chain([solver.last_step(), solver.next_step(), solver.time()])
            .zip(&v[10..17])
        {
            let err = (actual - expected).abs();
            assert!(err < 2e-8, "{line}: {actual} vs {expected}");
            max = max.max(err);
        }
        let (rhs, jac) = solver.evaluations();
        let counters = [
            ng,
            solver.steps(),
            rhs,
            jac,
            solver.last_order(),
            solver.order(),
            words.0,
            words.1,
            statistics.nonlinear_iterations,
            statistics.linear_iterations,
            statistics.preconditioner_solves,
            statistics.nonlinear_failures,
            statistics.linear_failures,
            func,
            fresh,
        ];
        assert_eq!(counters.map(|v| v as f64), v[17..], "{line}");
    }
    assert!(corrections.is_empty());
    eprintln!("maximum Krylov continuation difference {max:e}");
}

#[test]
fn rejected_corrector_change_keeps_the_accepted_history() {
    let functional = KrylovOptions {
        iteration: KrylovMethod::Functional,
        ..Default::default()
    };
    let mut s = Lsodpk::new(
        &Diagonal::Decay,
        0.,
        [1.; 4],
        0.1,
        [1e-7; 4],
        [1e-10; 4],
        Options::default(),
        Method::Bdf,
        functional,
    )
    .unwrap();
    let (real, integer) = s.work_lengths((0, 0)).unwrap();
    s.set_work_lengths(real, integer, (0, 0)).unwrap();
    s.advance(0.1, Task::At).unwrap();
    let mut control = s.clone();
    assert_eq!(
        s.reconfigure(
            Method::Adams,
            KrylovOptions::default(),
            Options::default(),
            StepLimits::default()
        ),
        Err(SolverError::InvalidInput)
    );
    assert_eq!(s.work_lengths((0, 0)).unwrap(), (real, integer));
    assert_eq!(
        s.advance(0.2, Task::At).unwrap(),
        control.advance(0.2, Task::At).unwrap()
    );
}
