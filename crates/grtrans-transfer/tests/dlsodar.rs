use grtrans_transfer::odepack::{Lsodar, Options, SolverError, Task};

#[test]
fn all_root_returns_match_the_original_driver() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodar.txt").lines();
    let targets = [0.35, 0.7, 0.9, 1.];
    for dir in [-1., 1.] {
        let rhs = |_: f64, y: &[f64; 2]| [dir * y[1], -dir * y[0]];
        let events = |t: f64, y: &[f64; 2]| {
            [
                y[0] - 0.25,
                2. * (y[0] - 0.25),
                (dir * t - 0.30) * (dir * t - 0.675),
                dir * t - 0.31,
                y[0],
            ]
        };
        for (i, task) in [
            Task::At,
            Task::Step,
            Task::Mesh,
            Task::AtBefore(dir),
            Task::StepBefore(dir),
        ]
        .into_iter()
        .enumerate()
        {
            let mut s = Lsodar::new(
                &rhs,
                &events,
                0.,
                [0., 1.],
                dir * targets[0],
                [1e-8; 2],
                [1e-10; 2],
                Options {
                    initial_step: dir * 0.002,
                    max_step: 0.15,
                    ..Options::default()
                },
            )
            .unwrap();
            let mut index = 0;
            for k in 1..=200 {
                let r: Vec<f64> = rows
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect();
                assert_eq!(r[..4], [dir, (i + 1) as f64, k as f64, (index + 1) as f64]);
                let v = s
                    .advance(&rhs, &events, dir * targets[index], task)
                    .unwrap();
                assert_eq!(
                    v.roots.map(u8::from).map(f64::from),
                    r[8..13],
                    "flags task {} return {k}",
                    i + 1
                );
                for (actual, reference) in
                    [v.time, v.state[0], v.state[1]].into_iter().zip(&r[5..8])
                {
                    assert!(
                        (actual - reference).abs() <= 2e-12,
                        "task {}, return {k}: {actual} vs {reference}",
                        i + 1
                    );
                }
                assert_eq!(
                    s.event_evaluations(),
                    r[13] as usize,
                    "event calls on task {}, return {k}",
                    i + 1
                );
                assert_eq!(v.roots.contains(&true), r[4] == 3.);
                assert_eq!(s.solver().steps(), r[14] as usize);
                if !v.roots.contains(&true) && v.time * dir >= targets[index] {
                    index += 1;
                }
                if index == 4 {
                    break;
                }
            }
            assert_eq!(index, 4);
        }
    }
    assert!(rows.next().is_none());
}

#[test]
fn rejects_persistent_initial_zeros_and_nonfinite_events() {
    let rhs = |_: f64, _: &[f64; 1]| [1.];
    let run = |g| Lsodar::new(&rhs, &g, 0., [0.], 1., [1e-6], [1e-9], Options::default()).err();
    assert_eq!(
        run((|_, _: &[f64; 1]| [0.]) as fn(f64, &[f64; 1]) -> [f64; 1]),
        Some(SolverError::InitialRoot)
    );
    assert_eq!(run(|_, _| [f64::NAN]), Some(SolverError::EventFunction));
}
