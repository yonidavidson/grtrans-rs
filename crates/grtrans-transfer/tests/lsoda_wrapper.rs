use grtrans_transfer::odepack::{
    lsoda_message, BandMatrix, LsodaWrapper, Options, StepLimits, System, Task,
};
use std::cell::Cell;

struct Decay {
    rate: f64,
    method: usize,
    calls: Cell<usize>,
    jacobians: Cell<usize>,
}

impl System<2> for Decay {
    fn rhs(&self, _: f64, y: &[f64; 2]) -> [f64; 2] {
        self.calls.set(self.calls.get() + 1);
        [-self.rate * y[0] + 0.25 * y[1], -2. * y[1]]
    }
    fn jacobian(&self, _: f64, _: &[f64; 2]) -> Option<[[f64; 2]; 2]> {
        if self.method != 1 {
            return None;
        }
        self.jacobians.set(self.jacobians.get() + 1);
        Some([[-self.rate, 0.25], [0., -2.]])
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; 2], band: &mut BandMatrix) -> bool {
        if self.method != 4 {
            return false;
        }
        self.jacobians.set(self.jacobians.get() + 1);
        band.set(0, 0, -self.rate);
        band.set(0, 1, 0.25);
        band.set(1, 1, -2.);
        true
    }
}

#[test]
fn incremental_grtrans_wrapper_and_reinitialization_match_native() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/lsoda_wrapper.txt").lines();
    let mut largest = 0.0f64;
    for case in 0..12 {
        let header: Vec<usize> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let [id, n, itol, iopt, itask, jt, istate, lrw, liw, calls] = header[..] else {
            panic!("invalid header");
        };
        assert_eq!([id, itol, istate, calls], [case, 1, 1, 0]);
        let options = Options {
            bandwidth: (jt >= 4).then_some((0, 1)),
            max_steps: if iopt == 1 { 1 } else { 500 },
            ..Default::default()
        };
        if case == 0 {
            let mut session =
                LsodaWrapper::<3>::new(0., 1e-8, 1e-6, options, StepLimits::default());
            assert_eq!((n, itask, jt, iopt), (3, 0, 1, 0));
            assert_eq!(session.work_lengths(), (lrw, liw));
            let mut y = [1.25, -0.625, 99.];
            let report = session.advance(
                &|_, _: &[f64; 3]| panic!("unexpected RHS"),
                &mut y,
                0.,
                None,
            );
            let record: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            assert_eq!(report.status, record[2].parse().unwrap());
            assert_eq!(
                lsoda_message(report.status).unwrap(),
                record[14..].join(" ")
            );
            assert_eq!(y, [1.25, -0.625, 99.]);
            continue;
        }
        assert_eq!(n, 2);
        let task = [
            Task::At,
            Task::Step,
            Task::Mesh,
            Task::AtBefore(1.),
            Task::StepBefore(1.),
        ][itask - 1];
        let system = Decay {
            rate: if (6..=9).contains(&case) { 600. } else { 1.5 },
            method: jt,
            calls: Cell::default(),
            jacobians: Cell::default(),
        };
        let mut session = LsodaWrapper::<2>::new(0., 1e-8, 1e-6, options, StepLimits::default());
        assert_eq!(session.work_lengths(), (lrw, liw));
        let mut storage = [1.25, -0.625, 99.];
        for step in 0..5 {
            let values: Vec<_> = lines.next().unwrap().split_whitespace().collect();
            assert_eq!(values[0].parse::<usize>().unwrap(), case);
            assert_eq!(values[1].parse::<usize>().unwrap(), step);
            let target: f64 = values[9].parse().unwrap();
            let report = session.advance(
                &system,
                (&mut storage[..2]).try_into().unwrap(),
                target,
                Some(task),
            );
            assert_eq!(session.saved_time(), values[10].parse::<f64>().unwrap());
            assert_eq!(
                report.status,
                values[2].parse().unwrap(),
                "case {case} step {step}"
            );
            assert_eq!(
                lsoda_message(report.status).unwrap(),
                values[14..].join(" ")
            );
            let counters: Vec<usize> = values[3..9].iter().map(|v| v.parse().unwrap()).collect();
            assert_eq!(report.stats, counters[..4], "case {case} step {step}");
            assert_eq!(
                [system.calls.get(), system.jacobians.get()],
                counters[4..],
                "case {case} step {step}"
            );
            for (&actual, word) in storage.iter().zip(&values[11..14]) {
                let expected: f64 = word.parse().unwrap();
                let error = (actual - expected).abs() / expected.abs().max(1.);
                largest = largest.max(error);
                assert!(
                    error < 2e-11,
                    "case {case} step {step}: {actual} vs {expected}"
                );
            }
            if report.status < 0 {
                break;
            }
        }
    }
    assert!(lines.next().is_none());
    println!("maximum scaled error {largest:e}");
}
