#[path = "../support/sparse_workspace.rs"]
mod sparse_workspace;
use grtrans_transfer::odepack::{
    dlsodis, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem, Lsodi, Method, Options,
    ResidualError, ResidualJacobian, ResidualPurpose, StepLimits, Task,
};
use std::cell::Cell;

struct Problem {
    dir: f64,
    phase: Cell<usize>,
    capture: Cell<bool>,
    checked: Cell<usize>,
    seeds: Vec<Vec<f64>>,
    workspace: Vec<Vec<f64>>,
}

impl Problem {
    fn coefficients(&self, i: usize, j: usize) -> (f64, f64) {
        let (i, j) = (i + 1, j + 1);
        let pattern = self.phase.get() - 1;
        let mass = if i == j {
            1. + i as f64 / 16.
        } else if i == j + 1 && (i + pattern).is_multiple_of(3) {
            0.0625
        } else {
            0.
        };
        let jac = if i == j {
            -((i * i) as f64) / 3.
        } else if (3 * i + 5 * j + i * j + pattern) % 7 < 2 {
            ((3 * i + j) % 5 + 1) as f64 / 8.
        } else {
            0.
        };
        (mass, self.dir * jac)
    }
    fn jac<const N: usize>(
        &self,
    ) -> impl Fn(f64, &[f64; N], &[f64; N], &mut ImplicitMatrix<N>) + '_ {
        |_, _, _, matrix| {
            for i in 0..N {
                for j in 0..N {
                    matrix.add(i, j, self.coefficients(i, j).1);
                }
            }
        }
    }
    fn source<const N: usize>(&self, mf: usize) -> ImplicitSparseSource<'static, N> {
        let columns = |mass| {
            (0..N)
                .map(|j| {
                    (0..N)
                        .filter(|&i| {
                            let (a, b) = self.coefficients(i, j);
                            (if mass { a } else { b }) != 0.
                        })
                        .collect()
                })
                .collect()
        };
        match mf / 100 {
            0 => ImplicitSparseSource::Supplied {
                mass: columns(true),
                jacobian: columns(false),
            },
            _ => ImplicitSparseSource::Driver {
                mass: (mf / 100 >= 3).then(|| columns(true)),
            },
        }
    }
    fn controls(&self, phase: usize, mf: usize) -> (Method, Options, StepLimits) {
        if self.phase.replace(phase) != phase {
            self.capture.set(mf >= 100);
        }
        let cap = [4, 3, 2, 3, 4, 2, 5][phase - 1];
        (
            if mf % 100 < 20 {
                Method::Adams
            } else {
                Method::Bdf
            },
            Options {
                initial_step: self.dir * 0.001,
                max_step: 0.1 / phase as f64,
                max_steps: 5000,
                ..Default::default()
            },
            StepLimits {
                adams_order: cap,
                bdf_order: cap,
                ..Default::default()
            },
        )
    }
    fn run<'a, const N: usize>(
        &self,
        session: &mut Lsodi<'a, N>,
        jac: &'a ResidualJacobian<'a, N>,
        rows: &[Vec<f64>],
    ) -> f64 {
        let mut worst = 0_f64;
        for (phase_index, group) in rows.as_chunks::<3>().0.iter().enumerate() {
            let mf = group[0][3] as usize;
            let (method, options, limits) = self.controls(group[0][1] as usize, mf);
            if phase_index > 0 {
                session
                    .reconfigure_dlsodis(
                        method,
                        self.source(mf),
                        (mf % 10 == 1).then_some(jac),
                        options,
                        limits,
                    )
                    .unwrap();
            }
            for row in group {
                let target = row[7];
                let task = if row[5] == 4. {
                    Task::AtBefore(target)
                } else {
                    Task::At
                };
                let (t, y) = session.advance(target, task).unwrap();
                let s = session.solver();
                assert_eq!(row[4], N as f64);
                assert_eq!(row[6], 2.);
                for (v, &r) in [t]
                    .into_iter()
                    .chain(y)
                    .chain([s.last_step(), s.next_step(), s.time()])
                    .zip(row[7..8 + N].iter().chain(&row[16..19]))
                {
                    let error = (v - r).abs();
                    assert!(error < 3e-8, "phase {} call {}: {v} vs {r}", row[1], row[2]);
                    worst = worst.max(error);
                }
                let expected = &self.workspace[(row[1] as usize - 1) * 3 + row[2] as usize - 1];
                assert_eq!(expected[..4], [row[0], row[1], row[2], N as f64]);
                sparse_workspace::compare(session.dlsodis_workspace().unwrap(), expected);
                let (nres, njac) = s.evaluations();
                let z = s.sparse_stats().unwrap();
                assert_eq!(
                    [
                        s.steps(),
                        nres,
                        njac,
                        s.last_order(),
                        s.order(),
                        z.nonzeros,
                        z.groups,
                        z.factorizations,
                        z.lower_nonzeros,
                        z.upper_nonzeros
                    ]
                    .map(|v| v as f64),
                    row[19..],
                    "phase {} call {}",
                    row[1],
                    row[2]
                );
            }
        }
        worst
    }
    fn reduce<'a, const N: usize, const M: usize>(
        &'a self,
        s: &Lsodi<'_, N>,
        jac: &'a ResidualJacobian<'a, M>,
        row: &[f64],
    ) -> Lsodi<'a, M> {
        let mf = row[3] as usize;
        let (method, options, limits) = self.controls(row[1] as usize, mf);
        s.reduce_dlsodis(
            self,
            method,
            self.source(mf),
            (mf % 10 == 1).then_some(jac),
            options,
            limits,
        )
        .unwrap()
    }
}

impl<const N: usize> ImplicitSystem<N> for Problem {
    fn residual(
        &self,
        t: f64,
        y: &[f64; N],
        s: &[f64; N],
        purpose: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        if self.capture.replace(false) {
            let row = &self.seeds[self.checked.get()];
            self.checked.set(self.checked.get() + 1);
            assert_eq!(
                row[..4],
                [
                    self.dir,
                    self.phase.get() as f64,
                    N as f64,
                    if purpose == ResidualPurpose::Full {
                        1.
                    } else {
                        -1.
                    }
                ]
            );
            // The last N values use the documented history-column stride.
            for (actual, &expected) in [t]
                .iter()
                .chain(y)
                .chain(s)
                .zip(row[4..5 + N].iter().chain(&row[5 + 2 * N..]))
            {
                assert!(
                    (actual - expected).abs() < 3e-8,
                    "discovery {actual} vs {expected}"
                );
            }
        }
        Ok(std::array::from_fn(|i| {
            (0..N).fold(0., |r, j| {
                let (a, b) = self.coefficients(i, j);
                r + b * y[j] - a * s[j]
            })
        }))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], matrix: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            for j in 0..N {
                matrix.add(i, j, self.coefficients(i, j).0);
            }
        }
    }
}

#[test]
fn sparse_implicit_structure_and_equation_changes() {
    for (reduce, fixture, seeds, workspace) in [
        (
            false,
            include_str!("../../../../reference/fixtures/fortran/implicit_sparse_changes.txt"),
            include_str!("../../../../reference/fixtures/fortran/implicit_sparse_seeds.txt"),
            include_str!("../../../../reference/fixtures/fortran/implicit_sparse_work.txt"),
        ),
        (
            true,
            include_str!("../../../../reference/fixtures/fortran/implicit_sparse_reductions.txt"),
            include_str!(
                "../../../../reference/fixtures/fortran/implicit_sparse_reduced_seeds.txt"
            ),
            include_str!("../../../../reference/fixtures/fortran/implicit_sparse_reduced_work.txt"),
        ),
    ] {
        let parse = |fixture: &str| -> Vec<Vec<f64>> {
            fixture
                .lines()
                .map(|line| {
                    line.split_whitespace()
                        .map(|s| s.parse().unwrap())
                        .collect()
                })
                .collect()
        };
        let rows = parse(fixture);
        let seeds = parse(seeds);
        let workspace = parse(workspace);
        assert_eq!(workspace.len(), 42);
        assert_eq!(seeds.len(), 10);
        assert_eq!(rows.len(), 42);
        let mut worst = 0_f64;
        for case in rows.as_chunks::<21>().0 {
            let p = Problem {
                dir: case[0][0],
                phase: Cell::new(1),
                capture: Cell::new(false),
                checked: Cell::new(0),
                workspace: workspace
                    .iter()
                    .filter(|r| r[0] == case[0][0])
                    .cloned()
                    .collect(),
                seeds: seeds
                    .iter()
                    .filter(|r| r[0] == case[0][0])
                    .cloned()
                    .collect(),
            };
            let (method, options, limits) = p.controls(1, 21);
            let jac = p.jac::<8>();
            let mut eight = dlsodis(
                p.source(21),
                &p,
                Some(&jac),
                0.,
                std::array::from_fn(|i| (i + 1) as f64 / 3.),
                None,
                case[0][7],
                [1e-7; 8],
                [1e-10; 8],
                options,
                method,
            )
            .unwrap();
            eight.set_step_limits(limits).unwrap();
            if reduce {
                worst = worst.max(p.run(&mut eight, &jac, &case[..3]));
                let jac5 = p.jac::<5>();
                let mut five = p.reduce(&eight, &jac5, &case[3]);
                worst = worst.max(p.run(&mut five, &jac5, &case[3..15]));
                let jac3 = p.jac::<3>();
                let mut three = p.reduce(&five, &jac3, &case[15]);
                worst = worst.max(p.run(&mut three, &jac3, &case[15..]));
            } else {
                worst = worst.max(p.run(&mut eight, &jac, case));
            }
            assert_eq!(p.checked.get(), 5);
        }
        eprintln!("DLSODIS reduce={reduce}, maximum absolute difference {worst:e}");
    }
}

#[test]
fn invalid_structure_preserves_the_accepted_sparse_session() {
    use grtrans_transfer::odepack::SolverError;
    let p = Problem {
        dir: 1.,
        phase: Cell::new(1),
        capture: Cell::new(false),
        checked: Cell::new(0),
        seeds: Vec::new(),
        workspace: Vec::new(),
    };
    let (method, options, limits) = p.controls(1, 21);
    let jac = p.jac::<3>();
    let mut solver = dlsodis(
        p.source(21),
        &p,
        Some(&jac),
        0.,
        [1., 2., 3.],
        None,
        0.2,
        [1e-7; 3],
        [1e-10; 3],
        options,
        method,
    )
    .unwrap();
    solver.advance(0.2, Task::At).unwrap();
    let mut untouched = solver.clone();
    let bad = ImplicitSparseSource::Supplied {
        mass: vec![vec![0], vec![3], vec![2]],
        jacobian: vec![vec![]; 3],
    };
    assert_eq!(
        solver.reconfigure_dlsodis(method, bad, Some(&jac), options, limits),
        Err(SolverError::InvalidInput)
    );
    assert!(matches!(
        solver.reduce_dlsodis(&p, method, p.source(21), Some(&jac), options, limits),
        Err(SolverError::InvalidInput)
    ));
    assert_eq!(
        solver.advance(0.4, Task::At).unwrap(),
        untouched.advance(0.4, Task::At).unwrap()
    );
    assert_eq!(
        solver.solver().sparse_stats(),
        untouched.solver().sparse_stats()
    );
}
