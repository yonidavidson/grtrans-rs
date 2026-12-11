use grtrans_transfer::odepack::{Lsodar, Options, SolverError, Task};
use std::cell::RefCell;

#[test]
fn compare_events_at_initialization_continuation_and_accepted_steps() {
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_event_checks.txt");
    let parse = |s: &str| {
        s.split_whitespace()
            .map(|f| f.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let label = lines.next().unwrap();
        let args = parse(label);
        let (mode, dir) = (args[0] as usize, args[1]);
        let task = match args[2] as u8 {
            1 => Task::At,
            3 => Task::Mesh,
            5 => Task::StepBefore(dir),
            _ => unreachable!(),
        };
        let calls = RefCell::new(Vec::new());
        let events = |t: f64, y: &[f64; 2]| {
            let z = t * dir;
            let g = match mode {
                0 => [z - 0.375, 2. * (z - 0.375), y[1] - 1.],
                1 => [z - 0.375, 0., y[1] - 1.],
                2 => [z - 0.4375, z - 0.625, 1.],
                3 => [z * z - 0.25, z - 0.25, z - 0.875],
                4 => [1., z + 1., 3.],
                _ => unreachable!(),
            };
            calls.borrow_mut().push([t, y[0], y[1], g[0], g[1], g[2]]);
            g
        };
        let rhs = |_: f64, _: &[f64; 2]| [1., -0.5];
        let mut solver = Lsodar::new(
            &rhs,
            &events,
            0.,
            [0., 1.],
            dir * 0.4375,
            [1e-8; 2],
            [1e-10; 2],
            Options {
                initial_step: dir * 0.125,
                max_step: 0.25,
                ..Options::default()
            },
        );
        while let Some(line) = lines.next() {
            let target: f64 = line
                .strip_prefix("target ")
                .unwrap()
                .trim()
                .parse()
                .unwrap();
            let mut expected_calls = Vec::new();
            let mut last_job = None;
            let mut outcome = None;
            let (record, native) = loop {
                let (record, values) = lines.next().unwrap().split_once(' ').unwrap();
                let values = parse(values);
                match record {
                    "job" => {
                        assert!(last_job.replace(values[0] as i32).is_none());
                    }
                    "exit" => {
                        assert!(last_job.take().is_some());
                        outcome = Some(values);
                    }
                    "event" => {
                        expected_calls.push((last_job.unwrap(), values));
                    }
                    "return" | "error" => break (record, values),
                    _ => panic!("unrecognized record {record}"),
                }
            };
            assert!(last_job.is_none());
            let close = |v: f64, r: f64| {
                assert!(
                    (v - r).abs() <= 3e-13,
                    "{label} at {target}: {v:e} versus {r:e}"
                )
            };
            if record == "error" {
                assert_eq!(native, [-3.]);
                assert_eq!(outcome.unwrap()[0], -1.);
                assert!(matches!(solver, Err(SolverError::InitialRoot)));
            } else {
                let solver = solver.as_mut().unwrap();
                let value = solver.advance(&rhs, &events, target, task).unwrap();
                let roots = value.roots.map(|r| u8::from(r) as f64);
                assert_eq!(native[0], if roots.contains(&1.) { 3. } else { 2. });
                assert_eq!(solver.event_evaluations(), native[1] as usize);
                assert_eq!(solver.solver().steps(), native[2] as usize);
                for (v, &r) in [value.time, value.state[0], value.state[1]]
                    .into_iter()
                    .zip(&native[3..6])
                {
                    close(v, r);
                }
                assert_eq!(roots, native[6..]);
                if let Some(exit) = outcome {
                    assert_eq!(exit[0], if roots.contains(&1.) { 1. } else { 0. });
                    assert_eq!(roots, exit[1..]);
                }
            }
            let actual = calls.take();
            assert_eq!(actual.len(), expected_calls.len(), "{label} at {target}");
            for (values, (job, expected)) in actual.iter().zip(expected_calls) {
                for (&v, r) in values.iter().zip(expected) {
                    assert!(
                        (v - r).abs() <= 3e-13,
                        "{label}, DRCHEK job {job}: {v} versus {r}"
                    );
                }
            }
        }
    }
}
