use grtrans_transfer::odepack::{
    dlsode, dlsodes, dlsodis, dlsoibt, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem,
    Iteration, KrylovMethod, KrylovOptions, KrylovSystem, Lsoda, Lsodar, Lsodi, Lsodkr, Lsodpk,
    Method, OdeSession, Options, ResidualError, ResidualPurpose, SparseCorrector, SparseSource,
    System, Task,
};
const N: usize = 4;
type State = [f64; N];
struct Decay {
    rate: State,
}
impl System<N> for Decay {
    fn rhs(&self, _: f64, y: &State) -> State {
        std::array::from_fn(|i| -self.rate[i] * y[i])
    }
}
impl KrylovSystem<N> for Decay {}
impl ImplicitSystem<N> for Decay {
    fn residual(
        &self,
        t: f64,
        y: &State,
        s: &State,
        _: ResidualPurpose,
    ) -> Result<State, ResidualError> {
        let rhs = self.rhs(t, y);
        Ok(std::array::from_fn(|i| rhs[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &State, m: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            m.add(i, i, 1.);
        }
    }
}

enum Driver<'a> {
    Direct(OdeSession<N>),
    Roots(Lsodar<N, 1>),
    Krylov(Lsodpk<'a, N>),
    KrylovRoots(Lsodkr<'a, N, 1>),
    Implicit(Lsodi<'a, N>),
}
impl Driver<'_> {
    fn solver(&self) -> &OdeSession<N> {
        match self {
            Self::Direct(s) => s,
            Self::Roots(s) => s.solver(),
            Self::Krylov(s) => s.solver(),
            Self::KrylovRoots(s) => s.solver(),
            Self::Implicit(s) => s.solver(),
        }
    }
    fn advance(
        &mut self,
        p: &Decay,
        event: &impl Fn(f64, &State) -> [f64; 1],
        target: f64,
        task: Task,
    ) -> (f64, bool) {
        match self {
            Self::Direct(s) => (s.advance(p, target, task).unwrap().0, false),
            Self::Roots(s) => {
                let r = s.advance(p, event, target, task).unwrap();
                (r.time, r.roots[0])
            }
            Self::Krylov(s) => (s.advance(target, task).unwrap().0, false),
            Self::KrylovRoots(s) => {
                let r = s.advance(event, target, task).unwrap();
                (r.time, r.roots[0])
            }
            Self::Implicit(s) => (s.advance(target, task).unwrap().0, false),
        }
    }
}

#[test]
fn accepted_local_errors_match_all_nine_native_drivers() {
    let rows: Vec<Vec<f64>> =
        include_str!("../../../reference/fixtures/fortran/ode_local_error.txt")
            .lines()
            .map(|l| l.split_whitespace().map(|v| v.parse().unwrap()).collect())
            .collect();
    assert_eq!(rows.len(), 224);
    let mut rows = rows.iter().peekable();
    let mut worst = 0_f64;
    for driver in 1..=9 {
        for dir in [-1., 1.] {
            for variant in [1, 2] {
                let mut p = Decay {
                    rate: std::array::from_fn(|i| dir * (i + 1) as f64 / 2.),
                };
                if matches!(driver, 3 | 4) && variant == 2 {
                    p.rate[3] = dir * 1200.;
                }
                let method = if variant == 1 {
                    Method::Adams
                } else {
                    Method::Bdf
                };
                let y = [1., -2., 3., -4.];
                let ydot = Some(p.rhs(0., &y));
                let (rt, at, target) = ([1e-6; N], [1e-8; N], dir * 0.05);
                let options = Options {
                    initial_step: dir * 0.0001,
                    max_step: 0.2,
                    max_steps: 5000,
                    ..Default::default()
                };
                let krylov = KrylovOptions {
                    iteration: KrylovMethod::Functional,
                    ..Default::default()
                };
                let event = |t: f64, _: &State| [t - dir * 0.27];
                let mut s = match driver {
                    1 => Driver::Direct(
                        dlsode(
                            &p,
                            0.,
                            y,
                            target,
                            rt,
                            at,
                            options,
                            method,
                            Iteration::Functional,
                        )
                        .unwrap(),
                    ),
                    2 => Driver::Direct(
                        dlsodes(
                            &p,
                            0.,
                            y,
                            target,
                            rt,
                            at,
                            options,
                            method,
                            SparseCorrector::Numerical,
                            SparseSource::Differences { threshold: 0. },
                        )
                        .unwrap(),
                    ),
                    3 => Driver::Direct(Lsoda::new(&p, 0., y, target, rt, at, options).unwrap()),
                    4 => Driver::Roots(
                        Lsodar::new(&p, &event, 0., y, target, rt, at, options).unwrap(),
                    ),
                    5 => Driver::Krylov(
                        Lsodpk::new(&p, 0., y, target, rt, at, options, method, krylov).unwrap(),
                    ),
                    6 => Driver::KrylovRoots(
                        Lsodkr::new(&p, &event, 0., y, target, rt, at, options, method, krylov)
                            .unwrap(),
                    ),
                    7 => Driver::Implicit(
                        Lsodi::new(&p, None, 0., y, ydot, target, rt, at, options, method).unwrap(),
                    ),
                    8 => Driver::Implicit(
                        dlsoibt(1, &p, None, 0., y, ydot, target, rt, at, options, method).unwrap(),
                    ),
                    _ => Driver::Implicit(
                        dlsodis(
                            ImplicitSparseSource::Driver { mass: None },
                            &p,
                            None,
                            0.,
                            y,
                            ydot,
                            target,
                            rt,
                            at,
                            options,
                            method,
                        )
                        .unwrap(),
                    ),
                };
                assert_eq!(s.solver().local_error(), None);
                let mut calls = 0;
                while rows
                    .peek()
                    .is_some_and(|v| v[..3] == [driver as f64, dir, variant as f64])
                {
                    let row = rows.next().unwrap();
                    let target = dir * [0.05, 0.25, 0.25, 0.6, 0.95, 1.2][row[3] as usize - 1];
                    let task = match row[4] as usize {
                        2 => Task::Step,
                        4 => Task::AtBefore(target),
                        _ => Task::At,
                    };
                    let (t, root) = s.advance(&p, &event, target, task);
                    let state = s.solver();
                    assert_eq!(root, row[5] == 3.);
                    assert_eq!(
                        [state.steps(), state.last_order(), state.order()].map(|v| v as f64),
                        row[6..9]
                    );
                    for (actual, expected) in
                        [t, state.last_step(), state.next_step(), state.time()]
                            .iter()
                            .zip(&row[9..13])
                    {
                        assert!((actual - expected).abs() < 1e-7, "mesh {row:?}");
                    }
                    for (&a, &b) in state.local_error().unwrap().iter().zip(&row[13..]) {
                        worst = worst.max((a - b).abs());
                        assert!(
                            (a - b).abs() < 5e-12,
                            "driver {driver} dir {dir} variant {variant} call {}: {a:e} vs {b:e}",
                            row[3]
                        );
                    }
                    calls += 1;
                }
                assert_eq!(calls, if matches!(driver, 4 | 6) { 7 } else { 6 });
            }
        }
    }
    assert!(rows.next().is_none());
    eprintln!("largest component difference in ACOR: {worst:e}");
}

#[test]
fn reduced_session_keeps_active_components_until_the_next_step() {
    let p = Decay {
        rate: [0.5, 1., 1.5, 2.],
    };
    let opts = Options::default();
    let mut s = dlsode(
        &p,
        0.,
        [1., -2., 3., -4.],
        0.25,
        [1e-6; N],
        [1e-8; N],
        opts,
        Method::Adams,
        Iteration::Functional,
    )
    .unwrap();
    s.advance(&p, 0.25, Task::At).unwrap();
    let before = *s.local_error().unwrap();
    let smaller = s
        .reduce_dlsode::<2>(Method::Bdf, Iteration::Functional, opts, Default::default())
        .unwrap();
    assert_eq!(smaller.local_error(), Some(&[before[0], before[1]]));
    assert_eq!(s.local_error(), Some(&before));
}
