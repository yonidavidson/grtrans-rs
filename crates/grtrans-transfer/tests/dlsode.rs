use grtrans_transfer::odepack::{dlsode, BandMatrix, Iteration, Method, Options, System, Task};

struct Problem {
    rate: f64,
    iteration: usize,
}
impl System<3> for Problem {
    fn rhs(&self, _: f64, y: &[f64; 3]) -> [f64; 3] {
        let [a, b, c] = *y;
        [
            -a + 0.01 * b,
            10. * a - 35. * b + 0.02 * c,
            2. * b - 65. * c,
        ]
        .map(|v| self.rate * v)
    }
    fn jacobian(&self, _: f64, _: &[f64; 3]) -> Option<[[f64; 3]; 3]> {
        (self.iteration == 1).then(|| {
            [[-1., 0.01, 0.], [10., -35., 0.02], [0., 2., -65.]]
                .map(|row| row.map(|v| self.rate * v))
        })
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; 3], m: &mut BandMatrix) -> bool {
        if self.iteration != 4 {
            return false;
        }
        for (i, j, v) in [
            (0, 0, -1.),
            (0, 1, 0.01),
            (1, 0, 10.),
            (1, 1, -35.),
            (1, 2, 0.02),
            (2, 1, 2.),
            (2, 2, -65.),
        ] {
            m.set(i, j, self.rate * v);
        }
        true
    }
}
#[test]
fn all_twelve_dlsode_method_flags_match_fortran() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsode.txt").lines();
    for rate in [-1., 1.] {
        for method in [Method::Adams, Method::Bdf] {
            for m in 0..=5 {
                let sys = Problem { rate, iteration: m };
                let iteration = match m {
                    0 => Iteration::Functional,
                    3 => Iteration::Diagonal,
                    _ => Iteration::Chord,
                };
                let opts = Options {
                    max_step: 0.09,
                    max_steps: 2000,
                    bandwidth: (m >= 4).then_some((1, 1)),
                    ..Options::default()
                };
                let mut solver = dlsode(
                    &sys,
                    0.,
                    [1., 2., 3.],
                    rate * 0.2,
                    [2e-7, 4e-7, 3e-7],
                    [1e-9, 4e-9, 3e-8],
                    opts,
                    method,
                    iteration,
                )
                .unwrap();
                for k in 1..=4 {
                    let r: Vec<f64> = rows
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|s| s.parse().unwrap())
                        .collect();
                    let (t, y) = solver
                        .advance(&sys, rate * k as f64 * 0.2, Task::At)
                        .unwrap();
                    let (rhs, jac) = solver.evaluations();
                    let flag = (if method == Method::Adams { 10 } else { 20 }) + m;
                    assert_eq!(r[..3], [rate, flag as f64, k as f64]);
                    assert_eq!(
                        [solver.steps(), rhs, jac, solver.order()].map(|v| v as f64),
                        r[7..11],
                        "MF {flag}, output {k}"
                    );
                    for (value, expected) in y.into_iter().zip(&r[4..7]) {
                        assert!(
                            (value - expected).abs() <= 5e-9 * (1. + expected.abs()),
                            "MF {flag}, output {k}: {value} vs {expected}"
                        );
                    }
                    assert_eq!(t, r[3]);
                }
            }
        }
    }
    assert!(rows.next().is_none());
}
