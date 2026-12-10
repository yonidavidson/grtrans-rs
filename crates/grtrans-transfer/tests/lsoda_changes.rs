use grtrans_transfer::odepack::{BandMatrix, Lsodar, Method, Options, StepLimits, System, Task};

struct Decay {
    sign: f64,
    rate: f64,
    analytic: bool,
}
impl<const N: usize> System<N> for Decay {
    fn rhs(&self, _: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            let v = -self.sign * self.rate * (i + 1) as f64 * y[i];
            if i == 0 {
                v
            } else {
                v + self.sign * 0.25 * y[i - 1]
            }
        })
    }
    fn jacobian(&self, _: f64, _: &[f64; N]) -> Option<[[f64; N]; N]> {
        self.analytic.then(|| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    if i == j {
                        -self.sign * self.rate * (j + 1) as f64
                    } else if i == j + 1 {
                        self.sign * 0.25
                    } else {
                        0.
                    }
                })
            })
        })
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; N], a: &mut BandMatrix) -> bool {
        if !self.analytic {
            return false;
        }
        for j in 0..N {
            a.set(j, j, -self.sign * self.rate * (j + 1) as f64);
            if j + 1 < N {
                a.set(j + 1, j, self.sign * 0.25);
            }
        }
        true
    }
}
fn check<const N: usize, const G: usize>(s: &mut Lsodar<N, G>, sys: &Decay, r: &[f64]) -> f64 {
    let target = r[9];
    let task = if r[8] == 4. {
        Task::AtBefore(target)
    } else {
        Task::At
    };
    let out = s.advance(sys, &|_, _| [1.; G], target, task).unwrap();
    let solver = s.solver();
    let mut worst = 0.0_f64;
    for (a, b) in [out.time]
        .into_iter()
        .chain(out.state)
        .chain([solver.last_step(), solver.next_step(), solver.time()])
        .zip(r[9..10 + N].iter().chain(&r[13..16]))
    {
        worst = worst.max((a - b).abs());
        assert!((a - b).abs() < 1e-8, "{r:?}: {a} vs {b}");
    }
    let (rhs, jac) = solver.evaluations();
    let (real, integer) = s.lsodar_work_lengths();
    let id = |m| if m == Method::Adams { 1 } else { 2 };
    assert_eq!(
        [
            s.event_evaluations(),
            solver.steps(),
            rhs,
            jac,
            solver.last_order(),
            solver.order(),
            real,
            integer,
            id(solver.last_method()),
            id(solver.method())
        ]
        .map(|v| v as f64),
        r[16..],
        "{r:?}"
    );
    worst
}

fn compare_driver<const G: usize>(driver: u8) {
    let corrected_counts =
        include_str!("../../../reference/fixtures/fortran/lsoda_changes_corrected_rhs.txt")
            .lines()
            .map(|line| {
                let (index, count) = line.split_once(' ').unwrap();
                (
                    index.parse::<usize>().unwrap(),
                    count.parse::<f64>().unwrap(),
                )
            })
            .collect::<std::collections::BTreeMap<_, _>>();

    let mut full = None;
    let mut pair: Option<Lsodar<2, G>> = None;
    let mut single: Option<Lsodar<1, G>> = None;
    let mut worst = 0.0_f64;
    for (index, line) in include_str!("../../../reference/fixtures/fortran/lsoda_changes.txt")
        .lines()
        .enumerate()
    {
        let mut r: Vec<f64> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        if let Some(&count) = corrected_counts.get(&(index + 1)) {
            // The original driver retains the old Jacobian selector during BDF.
            // Only the RHS count uses the native run with that selector refreshed.
            assert_ne!(r[18], count);
            r[18] = count;
        }
        if r[0] as u8 != driver {
            continue;
        }
        let n = r[7] as usize;
        let jt = r[6] as usize;
        let phase = r[4] as usize;
        let op = r[5] as usize;
        let sign = r[3];
        let sys = Decay {
            sign,
            rate: if r[1] == 1. { 500. } else { 1. },
            analytic: matches!(jt, 1 | 4),
        };
        let options = Options {
            initial_step: if phase == 1 { sign * 1e-5 } else { -sign },
            max_step: 0.024 / phase as f64,
            max_steps: 4000,
            bandwidth: (jt >= 4).then_some((1.min(n - 1), 1.min(n - 1))),
        };
        if phase == 1 && op == 1 {
            let mut s = Lsodar::<3, G>::new(
                &sys,
                &|_, _| [1.; G],
                0.,
                [1., 0.5, 0.25],
                r[9],
                [1e-7; 3],
                [1e-9; 3],
                options,
            )
            .unwrap();
            s.set_step_limits(StepLimits {
                min_step: 1e-12,
                adams_order: 5,
                bdf_order: 3,
            })
            .unwrap();
            full = Some(s);
            pair = None;
            single = None;
        }
        let diff = match n {
            3 => {
                let s = full.as_mut().unwrap();
                if phase > 1 && op == 1 {
                    s.reconfigure_lsodar(options, 1e-12).unwrap();
                }
                check(s, &sys, &r)
            }
            2 => {
                match &mut pair {
                    Some(s) if op == 1 => s.reconfigure_lsodar(options, 1e-12).unwrap(),
                    None => {
                        pair = Some(
                            full.as_ref()
                                .unwrap()
                                .reduce_lsodar::<2>(options, 1e-12)
                                .unwrap(),
                        )
                    }
                    Some(_) => {}
                }
                check(pair.as_mut().unwrap(), &sys, &r)
            }
            1 => {
                match &mut single {
                    Some(s) if op == 1 => s.reconfigure_lsodar(options, 1e-12).unwrap(),
                    None => {
                        single = Some(
                            pair.as_ref()
                                .unwrap()
                                .reduce_lsodar::<1>(options, 1e-12)
                                .unwrap(),
                        )
                    }
                    Some(_) => {}
                }
                check(single.as_mut().unwrap(), &sys, &r)
            }
            _ => unreachable!(),
        };
        worst = worst.max(diff);
    }
    eprintln!("driver {driver} maximum absolute difference {worst:e}");
}
#[test]
fn preserve_auto_switching_history_and_initial_work_leading_dimension() {
    compare_driver::<0>(1);
    compare_driver::<1>(2);
}
