use grtrans_transfer::odepack::{BandMatrix, Lsoda, Method, Options, System, Task};

struct Problem {
    lower: usize,
    upper: usize,
    analytic: bool,
}
impl Problem {
    fn entries(&self, mut visit: impl FnMut(usize, usize, f64)) {
        for j in 0..7usize {
            for i in j.saturating_sub(self.upper)..=(j + self.lower).min(6) {
                let value = if i == j {
                    if i == 0 {
                        -1.
                    } else {
                        -1200. - 10. * (i + 1) as f64
                    }
                } else {
                    (2 * (i + 1) + j + 1) as f64
                };
                visit(i, j, value);
            }
        }
    }
}
impl System<7> for Problem {
    fn rhs(&self, _: f64, y: &[f64; 7]) -> [f64; 7] {
        let mut f = [0.; 7];
        self.entries(|i, j, v| f[i] += v * y[j]);
        f
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; 7], matrix: &mut BandMatrix) -> bool {
        if self.analytic {
            self.entries(|i, j, v| matrix.set(i, j, v));
        }
        self.analytic
    }
}

#[test]
fn original_banded_solver_states_and_evaluations() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/odepack_band.txt").lines();
    for lower in 0..3 {
        let upper = 2 - lower;
        for jt in [4, 5] {
            let sys = Problem {
                lower,
                upper,
                analytic: jt == 4,
            };
            let mut solve = Lsoda::new(
                &sys,
                0.,
                std::array::from_fn(|i| 0.5 + 0.125 * (i + 1) as f64),
                0.25,
                [2e-7; 7],
                [1e-9; 7],
                Options {
                    initial_step: 1e-5,
                    max_step: 0.06,
                    max_steps: 2000,
                    bandwidth: Some((lower, upper)),
                },
            )
            .unwrap();
            for k in 1..=4 {
                let r: Vec<f64> = rows
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!([lower as f64, upper as f64, jt as f64, k as f64], r[..4]);
                let (_, y) = solve.advance(&sys, k as f64 * 0.25, Task::At).unwrap();
                let (rhs, jac) = solve.evaluations();
                assert_eq!(
                    [solve.steps(), rhs, jac, solve.order()].map(|n| n as f64),
                    r[11..15]
                );
                assert_eq!(solve.last_method(), Method::Bdf);
                for (value, expected) in y.into_iter().zip(&r[4..11]) {
                    assert!(
                        (value - expected).abs() < 1e-10 * (1. + expected.abs()),
                        "{value} vs {expected}"
                    );
                }
            }
        }
    }
    assert!(rows.next().is_none());
}
