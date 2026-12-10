use grtrans_transfer::odepack::{
    KrylovMethod, KrylovOptions, KrylovSystem, Lsodar, Lsodkr, Method, OdeSession, Options,
    RootOutput, SolverError, System, Task,
};

fn compare<const G: usize>(row: &[f64], out: RootOutput<1, G>, s: &Lsodar<1, G>) {
    let (real, integer) = s.lsodar_work_lengths();
    assert_eq!([real as f64, integer as f64], row[19..21]);
    compare_state(row, out, s.solver(), s.event_evaluations());
}

fn compare_state<const G: usize>(
    row: &[f64],
    out: RootOutput<1, G>,
    s: &OdeSession<1>,
    events: usize,
) {
    assert_eq!(out.roots.contains(&true), row[6] == 3.);
    for (got, want) in [out.time, out.state[0], s.time()]
        .into_iter()
        .zip(&row[7..10])
    {
        assert!((got - want).abs() < 1e-13, "{row:?}: {got} vs {want}");
    }
    let mut flags = [0.; 3];
    for (v, b) in flags.iter_mut().zip(out.roots) {
        *v = f64::from(b);
    }
    assert_eq!(flags, row[10..13]);
    let (rhs, jac) = s.evaluations();
    assert_eq!(
        [events, s.steps(), rhs, jac, s.last_order(), s.order(),].map(|v| v as f64),
        row[13..19],
        "{row:?}"
    );
}

#[test]
fn change_events_at_a_reported_root() {
    let rows: Vec<Vec<f64>> =
        include_str!("../../../reference/fixtures/fortran/lsodar_event_changes.txt")
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect()
            })
            .collect();
    let rhs = |_: f64, _: &[f64; 1]| [1.];
    for dir in [-1., 1.] {
        for route in 1..=5 {
            let run: Vec<_> = rows
                .iter()
                .filter(|r| r[0] == dir && r[1] == f64::from(route))
                .collect();
            let events = |t: f64, _: &[f64; 1]| [dir * t - 0.05];
            let target = dir * 0.6;
            let options = Options {
                initial_step: dir * 0.12,
                max_step: 0.12,
                ..Default::default()
            };
            let mut a =
                Lsodar::new(&rhs, &events, 0., [1.], target, [1e-7], [1e-9], options).unwrap();
            let output = a
                .advance(
                    &rhs,
                    &events,
                    if route == 5 { dir * 0.02 } else { target },
                    Task::At,
                )
                .unwrap();
            compare(run[0], output, &a);
            if route == 5 {
                assert_eq!(run[1][6], -3.);
                assert!(matches!(
                    a.with_event_count::<3>(),
                    Err(SolverError::InvalidInput)
                ));
            } else if route == 2 || route == 3 {
                let mut off = a.with_event_count::<0>().unwrap();
                for r in &run[1..] {
                    let task = match r[3] as u8 {
                        2 => Task::Step,
                        5 => Task::StepBefore(dir * 0.9),
                        _ => Task::At,
                    };
                    let out = off.advance(&rhs, &|_, _| [], target, task).unwrap();
                    compare(r, out, &off);
                }
            } else {
                let new_events =
                    |t: f64, _: &[f64; 1]| [dir * t - 0.08, dir * t - 0.08, dir * t - 0.22];
                if route == 4 {
                    a.set_lsodar_work_lengths(41, 50).unwrap();
                    assert_eq!(run[1][6], -7.);
                    assert!(matches!(
                        a.with_event_count::<3>(),
                        Err(SolverError::InsufficientWorkspace)
                    ));
                    a.set_lsodar_work_lengths(150, 50).unwrap();
                }
                let mut three = a.with_event_count::<3>().unwrap();
                let out = three.advance(&rhs, &new_events, target, Task::At).unwrap();
                // A failed native resize relocates work arrays before checking
                // capacity. Rust preserves the original event state for retry.
                let clean: Vec<_> = rows.iter().filter(|r| r[0] == dir && r[1] == 1.).collect();
                compare(clean[1], out, &three);
                let later = |t: f64, _: &[f64; 1]| [dir * t - 0.3];
                let mut one = three.with_event_count::<1>().unwrap();
                for r in &clean[2..] {
                    let out = one.advance(&rhs, &later, target, Task::At).unwrap();
                    compare(r, out, &one);
                }
            }
        }
    }
}

struct UnitRate;
impl System<1> for UnitRate {
    fn rhs(&self, _: f64, _: &[f64; 1]) -> [f64; 1] {
        [1.]
    }
}
impl KrylovSystem<1> for UnitRate {}

#[test]
fn change_the_event_count_on_a_krylov_session() {
    let rows: Vec<Vec<f64>> =
        include_str!("../../../reference/fixtures/fortran/lsodkr_event_changes.txt")
            .lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect()
            })
            .collect();
    for dir in [-1., 1.] {
        for route in [1, 2, 3, 5] {
            let run: Vec<_> = rows
                .iter()
                .filter(|r| r[0] == dir && r[1] == f64::from(route))
                .collect();
            let target = 0.6 * dir;
            let event = |t: f64, _: &[f64; 1]| [dir * t - 0.05];
            let options = Options {
                initial_step: 0.12 * dir,
                max_step: 0.12,
                ..Default::default()
            };
            let krylov = KrylovOptions {
                iteration: KrylovMethod::Functional,
                ..Default::default()
            };
            let mut a = Lsodkr::new(
                &UnitRate,
                &event,
                0.,
                [1.],
                target,
                [1e-7],
                [1e-9],
                options,
                Method::Adams,
                krylov,
            )
            .unwrap();
            let out = a
                .advance(
                    &event,
                    if route == 5 { 0.02 * dir } else { target },
                    Task::At,
                )
                .unwrap();
            compare_state(run[0], out, a.solver(), a.event_evaluations());
            if route == 5 {
                assert_eq!(run[1][6], -3.);
                assert!(matches!(
                    a.with_event_count::<3>(),
                    Err(SolverError::InvalidInput)
                ));
            } else if route == 1 {
                let mut three = a.with_event_count::<3>().unwrap();
                let out = three
                    .advance(
                        &|t, _| [dir * t - 0.08, dir * t - 0.08, dir * t - 0.22],
                        target,
                        Task::At,
                    )
                    .unwrap();
                compare_state(run[1], out, three.solver(), three.event_evaluations());
                let mut one = three.with_event_count::<1>().unwrap();
                for r in &run[2..] {
                    let out = one
                        .advance(&|t, _| [dir * t - 0.3], target, Task::At)
                        .unwrap();
                    compare_state(r, out, one.solver(), one.event_evaluations());
                }
            } else {
                let mut off = a.with_event_count::<0>().unwrap();
                for r in &run[1..] {
                    let task = match r[3] as u8 {
                        2 => Task::Step,
                        5 => Task::StepBefore(dir * 0.9),
                        _ => Task::At,
                    };
                    let out = off.advance(&|_, _| [], target, task).unwrap();
                    compare_state(r, out, off.solver(), off.event_evaluations());
                }
            }
        }
    }
}
