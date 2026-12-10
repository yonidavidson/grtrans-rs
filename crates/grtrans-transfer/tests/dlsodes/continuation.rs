#[path = "../support/sparse_workspace.rs"]
mod sparse_workspace;
use super::{
    coupling, dlsodes, Method, Options, Problem, SparseCorrector, SparsePattern, SparseSource, Task,
};
use grtrans_transfer::odepack::{OdeSession, StepLimits};

struct Phase {
    system: Problem,
    method: Method,
    corrector: SparseCorrector,
    moss: usize,
    options: Options,
    limits: StepLimits,
}
impl Phase {
    fn read(row: &[f64]) -> Self {
        let dir = row[0];
        let phase = row[1] as usize;
        let mf = row[3] as usize;
        let cap = [4, 3, 2, 3, 4, 2, 5][phase - 1];
        Self {
            system: Problem(dir, phase - 1),
            method: if mf % 100 < 20 {
                Method::Adams
            } else {
                Method::Bdf
            },
            corrector: [
                SparseCorrector::Functional,
                SparseCorrector::Analytic,
                SparseCorrector::Numerical,
                SparseCorrector::Diagonal,
            ][mf % 10],
            moss: mf / 100,
            options: Options {
                initial_step: dir * 0.001,
                max_step: 0.1 / phase as f64,
                max_steps: 5000,
                ..Default::default()
            },
            limits: StepLimits {
                adams_order: cap,
                bdf_order: cap,
                ..Default::default()
            },
        }
    }
    fn source<const N: usize>(&self) -> SparseSource {
        match self.moss {
            0 => SparseSource::Supplied(
                SparsePattern::new(
                    (0..N)
                        .map(|j| {
                            (0..N)
                                .filter(|&i| i != j && coupling(i, j, self.system.1) != 0.)
                                .collect()
                        })
                        .collect(),
                )
                .unwrap(),
            ),
            1 => SparseSource::Jacobian { threshold: 0. },
            _ => SparseSource::Differences { threshold: 0. },
        }
    }
    fn configure<const N: usize>(&self, s: &mut OdeSession<N>) {
        s.reconfigure_dlsodes(
            &self.system,
            self.method,
            self.corrector,
            self.source::<N>(),
            self.options,
            self.limits,
        )
        .unwrap()
    }
    fn reduce<const N: usize, const M: usize>(&self, s: &OdeSession<N>) -> OdeSession<M> {
        s.reduce_dlsodes(
            &self.system,
            self.method,
            self.corrector,
            self.source::<M>(),
            self.options,
            self.limits,
        )
        .unwrap()
    }
    fn compare<const N: usize>(
        &self,
        s: &mut OdeSession<N>,
        rows: &[Vec<f64>],
        workspace: &[Vec<f64>],
    ) -> f64 {
        let mut max = 0_f64;
        for row in rows {
            let target = row[7];
            let task = if row[5] == 4. {
                Task::AtBefore(target)
            } else {
                Task::At
            };
            let (t, y) = s.advance(&self.system, target, task).unwrap();
            assert_eq!(row[6], 2.);
            for (value, &reference) in [t]
                .into_iter()
                .chain(y)
                .chain([s.last_step(), s.next_step(), s.time()])
                .zip(row[7..8 + N].iter().chain(&row[16..19]))
            {
                let error = (value - reference).abs();
                assert!(error < 3e-8, "{row:?}: {value} vs {reference}");
                max = max.max(error);
            }
            let index =
                21 * usize::from(row[0] > 0.) + (row[1] as usize - 1) * 3 + row[2] as usize - 1;
            let expected = &workspace[index];
            assert_eq!(expected[..4], [row[0], row[1], row[2], N as f64]);
            sparse_workspace::compare(s.dlsodes_workspace().unwrap(), expected);
            let (rhs, jac) = s.evaluations();
            let z = s.sparse_stats().unwrap();
            assert_eq!(
                [
                    s.steps(),
                    rhs,
                    jac,
                    s.last_order(),
                    s.order(),
                    z.nonzeros,
                    z.groups,
                    z.factorizations,
                    z.lower_nonzeros,
                    z.upper_nonzeros
                ]
                .map(|x| x as f64),
                row[19..],
                "{row:?}"
            );
        }
        max
    }
}
fn compare(fixture: &str, reduce: bool) {
    let mut rows: Vec<Vec<f64>> = fixture
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), 42);
    let work_fixture = if reduce {
        include_str!("../../../../reference/fixtures/fortran/sparse_reduced_work.txt")
    } else {
        include_str!("../../../../reference/fixtures/fortran/sparse_work.txt")
    };
    let workspace: Vec<Vec<f64>> = work_fixture
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(workspace.len(), 42);
    // Only NFE, NJE and NLU use the fresh-matrix build. Every state, step,
    // order and structural statistic remains the original executable's output.
    let corrections =
        include_str!("../../../../reference/fixtures/fortran/sparse_refreshed_counts.txt");
    let mut changed = 0;
    for line in corrections.lines() {
        let v: Vec<usize> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        if v[0] == usize::from(reduce) {
            let row = &mut rows[v[1] - 1];
            for (i, &value) in [20, 21, 26].into_iter().zip(&v[2..]) {
                row[i] = value as f64;
            }
            changed += 1;
        }
    }
    assert_eq!(changed, 34);
    let mut max = 0_f64;
    for case in rows.as_chunks::<21>().0 {
        let p = Phase::read(&case[0]);
        let mut eight = dlsodes(
            &p.system,
            0.,
            std::array::from_fn(|i| (i + 1) as f64 / 3.),
            case[0][7],
            [1e-7; 8],
            [1e-10; 8],
            p.options,
            p.method,
            p.corrector,
            p.source::<8>(),
        )
        .unwrap();
        eight.set_step_limits(p.limits).unwrap();
        max = max.max(p.compare(&mut eight, &case[..3], &workspace));
        let mut five = None;
        let mut three = None;
        for part in case[3..].as_chunks::<3>().0 {
            let p = Phase::read(&part[0]);
            let n = part[0][4] as usize;
            if !reduce {
                p.configure(&mut eight);
                max = max.max(p.compare(&mut eight, part, &workspace));
            } else if n == 5 {
                if let Some(s) = &mut five {
                    p.configure(s)
                } else {
                    five = Some(p.reduce::<8, 5>(&eight));
                }
                max = max.max(p.compare(five.as_mut().unwrap(), part, &workspace));
            } else {
                if let Some(s) = &mut three {
                    p.configure(s)
                } else {
                    three = Some(p.reduce::<5, 3>(five.as_ref().unwrap()));
                }
                max = max.max(p.compare(three.as_mut().unwrap(), part, &workspace));
            }
        }
    }
    eprintln!("maximum DLSODES continuation difference {max:e}");
}
#[test]
fn change_sparse_pattern_and_iteration() {
    compare(
        include_str!("../../../../reference/fixtures/fortran/sparse_changes.txt"),
        false,
    )
}
#[test]
fn reduce_sparse_equations_and_change_pattern() {
    compare(
        include_str!("../../../../reference/fixtures/fortran/sparse_reductions.txt"),
        true,
    )
}

#[test]
fn rejected_sparse_pattern_preserves_accepted_history() {
    use grtrans_transfer::odepack::SolverError;
    let phase = Phase::read(&[1., 1., 1., 21.]);
    let mut solver = dlsodes(
        &phase.system,
        0.,
        [1.; 8],
        0.2,
        [1e-7; 8],
        [1e-10; 8],
        phase.options,
        phase.method,
        phase.corrector,
        phase.source::<8>(),
    )
    .unwrap();
    solver.advance(&phase.system, 0.2, Task::At).unwrap();
    let mut original = solver.clone();
    assert_eq!(
        solver.reconfigure_dlsodes(
            &phase.system,
            phase.method,
            phase.corrector,
            phase.source::<3>(),
            phase.options,
            phase.limits
        ),
        Err(SolverError::InvalidInput)
    );
    assert!(matches!(
        solver.reduce_dlsodes::<8>(
            &phase.system,
            phase.method,
            phase.corrector,
            phase.source::<8>(),
            phase.options,
            phase.limits
        ),
        Err(SolverError::InvalidInput)
    ));
    assert_eq!(
        solver.advance(&phase.system, 0.3, Task::At).unwrap(),
        original.advance(&phase.system, 0.3, Task::At).unwrap()
    );
    assert_eq!(solver.sparse_stats(), original.sparse_stats());
}
