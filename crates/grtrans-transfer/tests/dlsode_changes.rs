use grtrans_transfer::odepack::{
    dlsode, BandMatrix, Iteration, Method, OdeSession, Options, StepLimits, System, Task,
};

struct Problem {
    sign: f64,
    analytic: bool,
}
impl<const N: usize> System<N> for Problem {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            let diagonal = self.sign * (-((i + 1) as f64) * y[i] + 0.1 * (self.sign * t).sin());
            if i > 0 {
                diagonal + self.sign * 0.3 * y[i - 1]
            } else {
                diagonal
            }
        })
    }
    fn jacobian(&self, _: f64, _: &[f64; N]) -> Option<[[f64; N]; N]> {
        self.analytic.then(|| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    if i == j {
                        -self.sign * ((i + 1) as f64)
                    } else if i == j + 1 {
                        0.3 * self.sign
                    } else {
                        0.
                    }
                })
            })
        })
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; N], m: &mut BandMatrix) -> bool {
        if !self.analytic {
            return false;
        }
        for j in 0..N {
            m.set(j, j, -self.sign * ((j + 1) as f64));
            if j + 1 < N {
                m.set(j + 1, j, 0.3 * self.sign);
            }
        }
        true
    }
}

fn compare<const N: usize>(s: &mut OdeSession<N>, problem: &Problem, r: &[f64]) -> f64 {
    let target = r[8];
    let task = if r[6] == 4. {
        Task::AtBefore(target)
    } else {
        Task::At
    };
    let (t, y) = s.advance(problem, target, task).unwrap();
    let mut worst = 0_f64;
    for (index, (a, &want)) in [t]
        .into_iter()
        .chain(y)
        .chain([s.last_step(), s.next_step(), s.time()])
        .zip(r[8..9 + N].iter().chain(&r[12..15]))
        .enumerate()
    {
        let error = (a - want).abs();
        // RWORK(11:13) are adaptive mesh diagnostics. libm differences
        // accumulate across 400+ steps and several reconfigurations on macOS.
        let tolerance = if index <= N { 1e-7 } else { 5e-7 };
        assert!(error < tolerance, "{r:?}: {a} vs {want}");
        worst = worst.max(error);
    }
    let (f, j) = s.evaluations();
    let (lrw, liw) = s.dlsode_work_lengths().unwrap();
    assert_eq!(
        [s.steps(), f, j, s.last_order(), s.order(), lrw, liw]
            .map(|n| n as f64)
            .as_slice(),
        &r[15..],
        "{r:?}"
    );
    worst
}

#[test]
fn change_method_and_workspace_layout_on_the_same_history() {
    let data = include_str!("../../../reference/fixtures/fortran/dlsode_changes.txt");
    let mut session = None;
    let mut pair: Option<OdeSession<2>> = None;
    let mut single: Option<OdeSession<1>> = None;
    let mut worst = 0_f64;
    for line in data.lines() {
        let r: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let sign = r[0];
        let phase = r[2] as usize;
        let op = r[3] as usize;
        let n = r[7] as usize;
        let mf = r[4] as usize;
        let cap = r[5] as usize;
        let it = mf % 10;
        let problem = Problem {
            sign,
            analytic: matches!(it, 1 | 4),
        };
        let method = if mf < 20 { Method::Adams } else { Method::Bdf };
        let iteration = match it {
            0 => Iteration::Functional,
            3 => Iteration::Diagonal,
            _ => Iteration::Chord,
        };
        let options = Options {
            initial_step: sign * 1e-4,
            max_step: 0.18 / phase as f64,
            max_steps: 50000,
            bandwidth: (it >= 4).then_some((1, 1)),
        };
        let limits = StepLimits {
            min_step: 1e-12,
            adams_order: cap,
            bdf_order: cap,
        };
        if phase == 1 && op == 1 {
            let mut s = dlsode(
                &problem,
                0.,
                [1., 2., 0.25],
                sign * 0.8,
                [1e-8; 3],
                [1e-10; 3],
                options,
                method,
                iteration,
            )
            .unwrap();
            s.set_step_limits(limits).unwrap();
            session = Some(s);
            pair = None;
            single = None;
        }
        let err = match n {
            3 => {
                let s = session.as_mut().unwrap();
                if op == 1 && phase > 1 {
                    s.reconfigure_dlsode(method, iteration, options, limits)
                        .unwrap();
                }
                compare(s, &problem, &r)
            }
            2 => {
                match &mut pair {
                    Some(s) if op == 1 => s
                        .reconfigure_dlsode(method, iteration, options, limits)
                        .unwrap(),
                    None => {
                        pair = Some(
                            session
                                .as_ref()
                                .unwrap()
                                .reduce_dlsode(method, iteration, options, limits)
                                .unwrap(),
                        )
                    }
                    Some(_) => {}
                }
                compare(pair.as_mut().unwrap(), &problem, &r)
            }
            1 => {
                match &mut single {
                    Some(s) if op == 1 => s
                        .reconfigure_dlsode(method, iteration, options, limits)
                        .unwrap(),
                    None => {
                        single = Some(
                            pair.as_ref()
                                .unwrap()
                                .reduce_dlsode(method, iteration, options, limits)
                                .unwrap(),
                        )
                    }
                    Some(_) => {}
                }
                compare(single.as_mut().unwrap(), &problem, &r)
            }
            _ => unreachable!(),
        };
        worst = worst.max(err);
    }
    eprintln!("DLSODE ISTATE=3 maximum absolute error {worst:e}");
}
