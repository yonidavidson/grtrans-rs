use super::*;
use crate::odepack::{sparse::SparseState, Iteration, System};

const N: usize = 8;
struct Problem {
    mass: [[f64; N]; N],
    jac: [[f64; N]; N],
    failure: Option<ResidualError>,
}
impl Problem {
    fn new(family: usize, scenario: usize) -> Self {
        let mut mass = [[0.; N]; N];
        let mut jac = [[0.; N]; N];
        for i in 0..N {
            if scenario == 1 {
                if family == 5 {
                    jac[i][i] = 16.;
                }
            } else {
                mass[i][i] = 1. + 0.25 * (i + 1) as f64;
                jac[i][i] = -0.5 * (i + 1) as f64;
                if i > 0 {
                    mass[i][i - 1] = 0.0625;
                    jac[i][i - 1] = 0.25;
                }
                if i + 1 < N {
                    mass[i][i + 1] = -0.125;
                    jac[i][i + 1] = 0.125;
                }
            }
        }
        if family == 3 && scenario != 1 {
            mass[1][4] = 0.125;
            jac[6][3] = -0.375;
        }
        Self {
            mass,
            jac,
            failure: match scenario {
                2 => Some(ResidualError::Stop),
                3 => Some(ResidualError::Retry),
                _ => None,
            },
        }
    }
    fn add(entries: &[[f64; N]; N], p: &mut ImplicitMatrix<N>) {
        for (i, row) in entries.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                if v != 0. {
                    p.add(i, j, v);
                }
            }
        }
    }
}
impl System<N> for Problem {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            self.jac[i]
                .iter()
                .zip(y)
                .fold(t * (i + 1) as f64, |s, (a, b)| s + a * b)
        })
    }
    fn sparse_jacobian_column(&self, _: f64, _: &[f64; N], j: usize) -> Option<[f64; N]> {
        Some(std::array::from_fn(|i| self.jac[i][j]))
    }
}
impl ImplicitSystem<N> for Problem {
    fn residual(
        &self,
        t: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        if let Some(error) = self.failure {
            return Err(error);
        }
        let rhs = self.rhs(t, y);
        Ok(std::array::from_fn(|i| {
            self.mass[i]
                .iter()
                .zip(s)
                .fold(rhs[i], |v, (a, b)| v - a * b)
        }))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], matrix: &mut ImplicitMatrix<N>) {
        Self::add(&self.mass, matrix);
    }
}
fn close(actual: [f64; N], record: &str, label: &str) {
    let native: Vec<f64> = record
        .split_whitespace()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(native.len(), N);
    for (v, r) in actual.into_iter().zip(native) {
        assert!(
            (v - r).abs() <= 2e-12 * r.abs().max(1.),
            "{label}: {v:e} versus {r:e}"
        );
    }
}

#[test]
fn implicit_and_sparse_chord_matrices_match_native_preparation_and_substitution() {
    let data = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../reference/fixtures/fortran/ode_matrix_preparation.txt"
    ));
    let ints = |line: &str| {
        line.split_whitespace()
            .map(|s| s.parse::<usize>().unwrap())
            .collect::<Vec<_>>()
    };
    for case in data.split("case ").skip(1) {
        let mut lines = case.lines();
        let label = lines.next().unwrap();
        let args = ints(label);
        let [family, mode, scenario] = args[..] else {
            panic!("invalid case")
        };
        let p = Problem::new(family, scenario);
        let analytic = mode == 1;
        let columns: Vec<Vec<usize>> = (0..N)
            .map(|j| (j.saturating_sub(1)..=(j + 1).min(N - 1)).collect())
            .collect();
        let pattern = SparsePattern::new(columns).unwrap();
        let layout = match family {
            1 => Layout::Dense,
            2 => Layout::Band(1, 1),
            3 => Layout::Block(2),
            4 | 5 => sparse_layout(pattern.clone(), analytic, 0, 0).0,
            _ => unreachable!(),
        };
        let jac =
            |_: f64, _: &[f64; N], _: &[f64; N], m: &mut ImplicitMatrix<N>| Problem::add(&p.jac, m);
        let eq = Equations {
            system: &p,
            layout,
            jacobian: if analytic { Some(&jac) } else { None },
        };
        let t = 0.375;
        let y = std::array::from_fn(|i| 0.125 * (i + 1) as f64 - 0.375);
        let s = std::array::from_fn(|i| 0.25 - 0.125 * (i + 1) as f64);
        let w = std::array::from_fn(|i| 1. + 0.125 * (i + 1) as f64);
        let fixed = family == 5;
        let strategy = if fixed {
            Strategy::Fixed(Method::Bdf, Iteration::Chord)
        } else {
            Strategy::Implicit(Method::Bdf)
        };
        let rhs = p.rhs(t, &y);
        let mut state = Stepper::new(t, 0.125, 0., y, rhs, None, strategy);
        if family == 4 {
            state.implicit_stats = Some(SparseStats::default());
            let native = ints(lines.next().unwrap().strip_prefix("initial ").unwrap())[0];
            let initial = eq.initial(t, &y);
            let status = match &initial {
                Ok(_) => 0,
                Err(InitialDerivativeFailure::Residual(ResidualError::Stop)) => 2,
                Err(InitialDerivativeFailure::Residual(ResidualError::Retry)) => 3,
                Err(InitialDerivativeFailure::SingularMass) => 1,
                other => panic!("{other:?}"),
            };
            assert_eq!(status, native, "{label}");
            if let Ok(dy) = initial {
                close(dy, lines.next().unwrap(), label);
            }
        } else if fixed {
            state.sparse = Some(Box::new(SparseState::new(pattern, analytic, 0)));
        }
        while let Some(line) = lines.next() {
            let native = ints(line.strip_prefix("stage ").unwrap());
            let stage = native[0];
            state.h = if stage == 2 { -0.25 } else { 0.125 };
            let hl = state.h * 0.5;
            state.steps = stage - 1;
            state.coefficient_ratio = 1.;
            state.rhs_calls = 0;
            state.jac_calls = 0;
            let (status, current, nlu) = if fixed {
                let sparse = state.sparse.as_mut().unwrap();
                let old = sparse.stats.factorizations;
                sparse.failure = if stage == 3 { 2 } else { 0 };
                let ok = state.prepare_chord(&p, &w, 0.5, &rhs);
                let sparse = state.sparse.as_ref().unwrap();
                (
                    usize::from(!ok),
                    usize::from(sparse.current),
                    sparse.stats.factorizations - old,
                )
            } else {
                let old = state.implicit_stats.unwrap_or_default().factorizations;
                let result = eq.prepare(&mut state, &w, &s, hl);
                let status = match result {
                    Ok(r) if state.chord.is_some() => {
                        close(r, lines.next().unwrap(), label);
                        0
                    }
                    Ok(_) => 1,
                    Err(SolverError::ResidualStop) => 2,
                    Err(SolverError::ResidualRetry) => 3,
                    other => panic!("{other:?}"),
                };
                (
                    status,
                    1,
                    state.implicit_stats.unwrap_or_default().factorizations - old,
                )
            };
            assert_eq!(
                [status, current, state.rhs_calls, state.jac_calls, nlu],
                native[1..],
                "{label}, stage {stage}"
            );
            if status == 0 {
                for j in 0..N {
                    let mut x = [0.; N];
                    x[j] = 1.;
                    assert!(state.chord.as_mut().unwrap().solve(&mut x, hl));
                    close(x, lines.next().unwrap(), label);
                }
            }
        }
    }
}
