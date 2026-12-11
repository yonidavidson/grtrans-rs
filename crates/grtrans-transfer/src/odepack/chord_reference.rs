use super::{BandMatrix, Factorization, Iteration, Method, Stepper, Strategy, System};

const N: usize = 5;
struct Problem {
    mode: usize,
    scenario: usize,
}
impl Problem {
    fn coefficient(&self, i: usize, j: usize) -> f64 {
        if self.scenario == 2 {
            return if i == j { 8. } else { 0. };
        }
        if i == j {
            -0.5 * (i + 1) as f64
        } else if i == j + 1 {
            0.25
        } else if j == i + 1 {
            -0.125
        } else if self.mode < 4 && i == N - 1 && j == 0 {
            0.375
        } else {
            0.
        }
    }
}
impl System<N> for Problem {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            let initial = if self.scenario == 2 {
                0.
            } else {
                (i + 1) as f64 * t
            };
            y.iter()
                .enumerate()
                .fold(initial, |sum, (j, y)| sum + self.coefficient(i, j) * y)
        })
    }
    fn jacobian(&self, _: f64, _: &[f64; N]) -> Option<[[f64; N]; N]> {
        (self.mode == 1)
            .then(|| std::array::from_fn(|i| std::array::from_fn(|j| self.coefficient(i, j))))
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; N], a: &mut BandMatrix) -> bool {
        if self.mode != 4 {
            return false;
        }
        for j in 0..N {
            for i in j.saturating_sub(1)..=(j + 1).min(N - 1) {
                a.set(i, j, self.coefficient(i, j));
            }
        }
        true
    }
}
fn close(v: f64, r: f64, case: &str) {
    assert!(
        (v - r).abs() <= 2e-13 * r.abs().max(1.),
        "{case}: {v:e} versus {r:e}"
    );
}
fn values(s: &str) -> Vec<f64> {
    s.split_whitespace()
        .skip(1)
        .map(|v| v.parse().unwrap())
        .collect()
}

#[test]
fn compare_both_jacobian_preparations_and_solutions_to_each_basis_vector() {
    let fixture = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../reference/fixtures/fortran/ode_chord_matrices.txt"
    ));
    let (cases, singular) = fixture.split_once("singular ").unwrap();
    for case in cases.split("case ").skip(1) {
        let mut lines = case.lines();
        let label = lines.next().unwrap();
        let args: Vec<usize> = label
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let [driver, mode, scenario] = args[..] else {
            panic!("invalid case")
        };
        let p = Problem { mode, scenario };
        let strategy = if driver == 2 {
            Strategy::Auto
        } else {
            Strategy::Fixed(
                Method::Bdf,
                if mode == 3 {
                    Iteration::Diagonal
                } else {
                    Iteration::Chord
                },
            )
        };
        let h = if scenario == 1 { -0.125 } else { 0.25 };
        let t = 0.375;
        let y = if scenario == 3 {
            [0.; N]
        } else {
            [0., -0.5, 0.75, 0.125, 1.5]
        };
        let w = [3., 5., 2., 8., 4.];
        let f = p.rhs(t, &y);
        let mut s = Stepper::new(t, h, 0., y, f, (mode >= 4).then_some((1, 1)), strategy);
        s.history[1] = f.map(|v| h * v - 10.);
        if scenario == 3 {
            s.history[1][0] = h * f[0];
        }
        let ok = s.prepare_chord(&p, &w, 0.5, &f);
        let native = values(lines.next().unwrap());
        assert_eq!(ok, native[0] == 0., "{label}");
        assert_eq!(native[1], 1.);
        assert_eq!(
            [s.rhs_calls - 1, s.jac_calls].map(|v| v as f64),
            native[2..4],
            "{label}"
        );
        if driver == 2 {
            close(s.pdnorm, native[4], label);
        }
        if !ok {
            assert!(lines.next().is_none());
            continue;
        }
        for j in 0..N + 2 {
            let mut x = if j < N {
                let mut v = [0.; N];
                v[j] = 1.;
                v
            } else {
                std::array::from_fn(|i| 0.25 * (i + 1) as f64 - (j + 1) as f64)
            };
            let hl = if j == N { 0.625 * h * 0.5 } else { h * 0.5 };
            let native = values(lines.next().unwrap());
            assert_eq!(
                s.chord.as_mut().unwrap().solve(&mut x, hl),
                native[0] == 0.,
                "{label}"
            );
            for (v, &r) in x.iter().zip(&native[1..]) {
                close(*v, r, label);
            }
        }
        assert!(lines.next().is_none());
    }
    let mut lu = Factorization::Diagonal {
        inverse: [0.5, 2., 1., 1., 1.],
        previous_hl: 0.125,
    };
    let mut x = [1., 2., 3., 4., 5.];
    let native: Vec<f64> = singular
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(lu.solve(&mut x, 0.25), native[0] == 0.);
    assert_eq!(x, native[1..6]);
    let Factorization::Diagonal {
        inverse,
        previous_hl,
    } = lu
    else {
        unreachable!()
    };
    assert_eq!(previous_hl, native[6]);
    assert_eq!(inverse, native[7..]);
}
