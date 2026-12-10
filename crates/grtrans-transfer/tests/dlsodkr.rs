use grtrans_transfer::odepack::{
    KrylovMethod, KrylovOptions, KrylovSystem, Lsodkr, Method, Options, PreconditionerError,
    Preconditioning, SolveSide, System, Task,
};
use std::cell::Cell;

struct Relaxation {
    direction: f64,
    fresh: Cell<usize>,
    reuse: Cell<usize>,
}
impl Relaxation {
    fn rate(&self, i: usize, time: f64) -> f64 {
        let factor = if self.direction * time < 0.8 {
            100.
        } else {
            2.
        };
        factor * (i + 1) as f64
    }
    fn events(&self, time: f64, y: &[f64; 2]) -> [f64; 3] {
        let x = self.direction * time;
        [x * (x - 0.125), y[0] - 0.625, x - 1.25]
    }
}
impl System<2> for Relaxation {
    fn rhs(&self, t: f64, y: &[f64; 2]) -> [f64; 2] {
        let denom = 1. + self.direction * t;
        std::array::from_fn(|i| {
            let p = (i + 1) as f64 / denom;
            self.direction * (self.rate(i, t) * (p - y[i]) - p / denom)
        })
    }
}
impl KrylovSystem<2> for Relaxation {
    fn setup_with_reuse(
        &self,
        _: f64,
        _: &[f64; 2],
        _: &[f64; 2],
        _: &[f64; 2],
        _: f64,
        reuse: bool,
    ) -> Result<(), PreconditionerError> {
        let count = if reuse { &self.reuse } else { &self.fresh };
        count.set(count.get() + 1);
        Ok(())
    }
    fn precondition(
        &self,
        t: f64,
        _: &[f64; 2],
        _: &[f64; 2],
        hl: f64,
        _: SolveSide,
        b: &mut [f64; 2],
    ) -> Result<(), PreconditionerError> {
        for (i, v) in b.iter_mut().enumerate() {
            *v /= 1. + hl * self.direction * self.rate(i, t);
        }
        Ok(())
    }
}
fn counters<const G: usize>(s: &Lsodkr<2, G>, p: &Relaxation) -> [f64; 15] {
    let st = s.solver();
    let (rhs, jac) = st.evaluations();
    let stats = s.statistics();
    let (func, fresh) = s.corrector_statistics();
    [
        s.event_evaluations(),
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
        func,
        fresh,
        p.fresh.get(),
        p.reuse.get(),
    ]
    .map(|v| v as f64)
}
#[test]
fn compares_switches_events_and_jacobian_reuse() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodkr.txt").lines();
    let mut worst = 0_f64;
    for dir in [-1., 1.] {
        for (method_id, method) in [(1, Method::Adams), (2, Method::Bdf)] {
            for (it, iteration) in [
                (0, KrylovMethod::Functional),
                (1, KrylovMethod::Iom),
                (2, KrylovMethod::Gmres),
                (3, KrylovMethod::Cg),
                (4, KrylovMethod::ScaledCg),
                (9, KrylovMethod::User),
            ] {
                for initial in [0., 1.] {
                    let p = Relaxation {
                        direction: dir,
                        fresh: Cell::new(0),
                        reuse: Cell::new(0),
                    };
                    let events = |t, y: &[f64; 2]| p.events(t, y);
                    let opts = Options {
                        initial_step: initial * dir * 0.001,
                        max_steps: 5000,
                        ..Default::default()
                    };
                    let krylov = KrylovOptions {
                        iteration,
                        preconditioning: Preconditioning::Left,
                        setup: true,
                        ..Default::default()
                    };
                    let mf = method_id * 10 + it;
                    let mut s = Lsodkr::new(
                        &p,
                        &events,
                        0.,
                        [1.125, 2.25],
                        dir * 0.25,
                        [1e-6; 2],
                        [1e-8; 2],
                        opts,
                        method,
                        krylov,
                    )
                    .unwrap();
                    for (k, target) in [0.25, 1., 3.].into_iter().enumerate() {
                        loop {
                            let line = rows.next().unwrap();
                            let r: Vec<_> = line
                                .split_whitespace()
                                .map(|v| v.parse::<f64>().unwrap())
                                .collect();
                            let out = s.advance(&events, dir * target, Task::At).unwrap();
                            let root = out.roots.contains(&true);
                            assert_eq!(
                                r[..5],
                                [
                                    dir,
                                    mf as f64,
                                    initial,
                                    (k + 1) as f64,
                                    if root { 3. } else { 2. }
                                ],
                                "{line}"
                            );
                            assert_eq!(
                                out.roots,
                                r[8..11]
                                    .iter()
                                    .map(|v| *v == 1.)
                                    .collect::<Vec<_>>()
                                    .as_slice()
                            );
                            let err = [out.time, out.state[0], out.state[1]]
                                .into_iter()
                                .zip(&r[5..8])
                                .map(|(a, b)| {
                                    assert!(a.is_finite());
                                    (a - b).abs()
                                })
                                .fold(0_f64, f64::max);
                            worst = worst.max(err);
                            let counts = counters(&s, &p);
                            assert_eq!(counts, r[11..], "{line}, state/time error {err:e}");
                            if !root {
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
    for dir in [-1., 1.] {
        let p = Relaxation {
            direction: dir,
            fresh: Cell::new(0),
            reuse: Cell::new(0),
        };
        let no_events = |_: f64, _: &[f64; 2]| -> [f64; 0] { panic!("no events registered") };
        let mut s = Lsodkr::new(
            &p,
            &no_events,
            0.,
            [1.125, 2.25],
            dir,
            [1e-6; 2],
            [1e-8; 2],
            Options::default(),
            Method::Bdf,
            KrylovOptions::default(),
        )
        .unwrap();
        for target in [dir, 2. * dir] {
            let r: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let out = s
                .advance(&no_events, target, Task::AtBefore(2. * dir))
                .unwrap();
            assert_eq!(out.time, r[5]);
            for (v, w) in out.state.iter().zip(&r[6..8]) {
                assert!(v.is_finite());
                worst = worst.max((v - w).abs());
            }
            assert_eq!(counters(&s, &p), r[11..]);
        }
    }
    assert!(rows.next().is_none());
    eprintln!("maximum absolute state or root-time error {worst:e}");
    assert!(worst < 1e-8);
}
