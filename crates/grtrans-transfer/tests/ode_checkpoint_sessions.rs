use grtrans_transfer::odepack::{
    dlsode, dlsodes, Iteration, KrylovOptions, KrylovSystem, Lsodar, Lsodkr, Lsodpk, Method,
    OdeSession, Options, Preconditioning, RootOutput, SparseCorrector, SparseSource, System, Task,
};

struct Decay(f64);
impl System<2> for Decay {
    fn rhs(&self, _: f64, y: &[f64; 2]) -> [f64; 2] {
        [self.0 * (-2. * y[0] + 0.25 * y[1]), -self.0 * 47. * y[1]]
    }
}
impl KrylovSystem<2> for Decay {}
impl Decay {
    fn event(&self, t: f64, _: &[f64; 2]) -> [f64; 1] {
        [(self.0 * t - 0.125) * (self.0 * t - 0.375)]
    }
}

#[derive(Clone)]
enum Runner<'a> {
    Plain(OdeSession<2>),
    Roots(Lsodar<2, 1>),
    Krylov(Lsodpk<'a, 2>),
    KrylovRoots(Lsodkr<'a, 2, 1>),
}
impl<'a> Runner<'a> {
    fn new(kind: usize, p: &'a Decay, target: f64) -> Self {
        let options = Options {
            initial_step: p.0 * 0.001,
            max_step: 0.125,
            ..Default::default()
        };
        let y = if p.0 > 0. {
            [1.25, -0.625]
        } else {
            [0.875, 1.5]
        };
        let (rt, at) = ([1e-7; 2], [1e-10; 2]);
        let events = |t, y: &[f64; 2]| p.event(t, y);
        match kind {
            1 => Self::Plain(
                dlsode(
                    p,
                    0.,
                    y,
                    target,
                    rt,
                    at,
                    options,
                    Method::Bdf,
                    Iteration::Chord,
                )
                .unwrap(),
            ),
            2 => Self::Plain(
                dlsodes(
                    p,
                    0.,
                    y,
                    target,
                    rt,
                    at,
                    options,
                    Method::Bdf,
                    SparseCorrector::Numerical,
                    SparseSource::Differences { threshold: 0. },
                )
                .unwrap(),
            ),
            3 => Self::Plain(OdeSession::new(p, 0., y, target, rt, at, options).unwrap()),
            4 => Self::Roots(Lsodar::new(p, &events, 0., y, target, rt, at, options).unwrap()),
            5 => Self::Krylov(
                Lsodpk::new(
                    p,
                    0.,
                    y,
                    target,
                    rt,
                    at,
                    options,
                    Method::Bdf,
                    KrylovOptions::default(),
                )
                .unwrap(),
            ),
            6 => Self::KrylovRoots(
                Lsodkr::new(
                    p,
                    &events,
                    0.,
                    y,
                    target,
                    rt,
                    at,
                    options,
                    Method::Bdf,
                    KrylovOptions {
                        preconditioning: Preconditioning::Left,
                        setup: true,
                        ..KrylovOptions::default()
                    },
                )
                .unwrap(),
            ),
            _ => unreachable!(),
        }
    }
    fn advance(&mut self, p: &Decay, target: f64) -> RootOutput<2, 1> {
        let e = |t, y: &[f64; 2]| p.event(t, y);
        let (time, state) = match self {
            Self::Plain(s) => s.advance(p, target, Task::At).unwrap(),
            Self::Roots(s) => return s.advance(p, &e, target, Task::At).unwrap(),
            Self::Krylov(s) => s.advance(target, Task::At).unwrap(),
            Self::KrylovRoots(s) => return s.advance(&e, target, Task::At).unwrap(),
        };
        RootOutput {
            time,
            state,
            roots: [false],
        }
    }
    fn stats(&self) -> [usize; 6] {
        let (s, ge) = match self {
            Self::Plain(s) => (s, 0),
            Self::Roots(s) => (s.solver(), s.event_evaluations()),
            Self::Krylov(s) => (s.solver(), 0),
            Self::KrylovRoots(s) => (s.solver(), s.event_evaluations()),
        };
        let (f, j) = s.evaluations();
        [s.steps(), f, j, s.last_order(), s.order(), ge]
    }
}

#[test]
fn interleave_two_problems_and_branch_an_existing_checkpoint() {
    let cases = include_str!("../../../reference/fixtures/fortran/ode_checkpoint_sessions.txt");
    let mut corrected =
        include_str!("../../../reference/fixtures/fortran/ode_checkpoint_switches.txt").lines();
    let mut overlaps = 0;
    let problems = [Decay(1.), Decay(-1.)];
    for case in cases.split("case ").skip(1) {
        let mut lines = case.lines();
        let kind = lines.next().unwrap().parse::<usize>().unwrap();
        let mut paths: [Option<Runner<'_>>; 3] = [None, None, None];
        let mut step = 0;
        let mut switch = None;
        for line in lines {
            if line.starts_with("switch ") {
                let fixed = corrected.next().unwrap();
                overlaps += usize::from(line != fixed);
                let pair = |s: &str| {
                    let mut values = s
                        .strip_prefix("switch ")
                        .unwrap()
                        .split_whitespace()
                        .map(|v| v.parse::<usize>().unwrap());
                    (values.next().unwrap(), values.next().unwrap())
                };
                let (functional, _) = pair(line);
                let (fixed_functional, fresh) = pair(fixed);
                assert_eq!(functional, fixed_functional);
                switch = Some((functional, fresh));
                continue;
            }
            let args: Vec<f64> = line
                .strip_prefix("step ")
                .unwrap()
                .split_whitespace()
                .map(|f| f.parse().unwrap())
                .collect();
            let slot = args[0] as usize - 1;
            let target = args[2];
            let p = &problems[usize::from(slot == 1)];
            let solver = paths[slot].get_or_insert_with(|| Runner::new(kind, p, target));
            let output = solver.advance(p, target);
            if let Runner::KrylovRoots(s) = solver {
                assert_eq!(Some(s.corrector_statistics()), switch.take());
            }
            let root = output.roots[0];
            assert_eq!(root, args[6] != 0., "case {kind} step {step}");
            assert_eq!(if root { 3 } else { 2 }, args[1] as i32);
            for (v, &r) in [output.time, output.state[0], output.state[1]]
                .into_iter()
                .zip(&args[3..6])
            {
                assert!(
                    (v - r).abs() <= 3e-11 * r.abs().max(1.),
                    "case {kind} step {step}: {v:e} versus {r:e}"
                );
            }
            assert_eq!(
                solver.stats().map(|i| i as f64),
                args[7..],
                "case {kind} step {step}"
            );
            if step == 0 {
                paths[2] = Some(solver.clone());
            }
            step += 1;
        }
        assert_eq!(step, 13);
    }
    assert_eq!(overlaps, 11);
    assert!(corrected.next().is_none());
}
