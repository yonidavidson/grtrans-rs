use grtrans_transfer::odepack::{
    dlsodis, ImplicitMatrix, ImplicitSparseSource, Method, Options, Task,
};
use std::cell::Cell;
#[path = "support/implicit_problem.rs"]
mod implicit_problem;
use implicit_problem::{Problem, N};

#[test]
fn agrees_with_all_five_sparse_structure_modes() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodis.txt").lines();
    let mut worst = 0_f64;
    for dir in [-1., 1.] {
        for initial in 0..3 {
            let p = Problem {
                dir,
                algebraic: initial == 2,
                signal: Cell::new(None),
            };
            let jac =
                |t: f64, y: &[f64; N], s: &[f64; N], m: &mut ImplicitMatrix<N>| p.jac(t, y, s, m);
            let structure = |mass: bool| {
                (0..N)
                    .map(|j| {
                        (0..N)
                            .filter(|&i| {
                                if p.algebraic && i == N - 1 {
                                    return !mass && j >= N - 2;
                                }
                                i.abs_diff(j) <= 1
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            };
            for (mi, method) in [(1, Method::Adams), (2, Method::Bdf)] {
                if initial == 2 && mi == 1 {
                    continue;
                }
                for moss in 0..5 {
                    for mit in 1..=2 {
                        let source = match moss {
                            0 => ImplicitSparseSource::Supplied {
                                mass: structure(true),
                                jacobian: structure(false),
                            },
                            _ if initial == 0 => ImplicitSparseSource::Driver {
                                mass: (moss >= 3).then(|| structure(true)),
                            },
                            1 | 3 => ImplicitSparseSource::Jacobian {
                                mass: (moss == 3).then(|| structure(true)),
                                jacobian: &jac,
                            },
                            _ => ImplicitSparseSource::Differences {
                                mass: (moss == 4).then(|| structure(true)),
                            },
                        };
                        let y = std::array::from_fn(|i| (i + 1) as f64);
                        let mf = 100 * moss + 10 * mi + mit;
                        let mut solver = dlsodis(
                            source,
                            &p,
                            if mit == 1 { Some(&jac) } else { None },
                            0.,
                            y,
                            (initial != 0).then(|| y.map(|x| -dir * x)),
                            dir * 0.04,
                            [1e-7; N],
                            [1e-9; N],
                            Options::default(),
                            method,
                        )
                        .unwrap();
                        for (k, target) in [0.04, 0.35, 1.5].into_iter().enumerate() {
                            let r: Vec<_> = rows
                                .next()
                                .unwrap()
                                .split_whitespace()
                                .map(|s| s.parse::<f64>().unwrap())
                                .collect();
                            assert_eq!(r[..4], [dir, initial as f64, mf as f64, (k + 1) as f64]);
                            let (t, y) = solver.advance(dir * target, Task::At).unwrap();
                            assert_eq!(t, r[4]);
                            for (v, reference) in y.iter().zip(&r[5..]) {
                                assert!(v.is_finite());
                                worst = worst.max((v - reference).abs());
                            }
                            let state = solver.solver();
                            let s = state.sparse_stats().unwrap();
                            let (nres, njac) = state.evaluations();
                            let counts = [
                                state.steps(),
                                nres,
                                njac,
                                state.last_order(),
                                state.order(),
                                s.nonzeros,
                                s.groups,
                                s.factorizations,
                                s.lower_nonzeros,
                                s.upper_nonzeros,
                            ]
                            .map(|x| x as f64);
                            assert_eq!(counts,r[10..],"sparse solver statistics for direction {dir}, initialization {initial}, MF={mf}");
                        }
                    }
                }
            }
        }
    }
    assert!(worst < 2e-8, "maximum absolute state error {worst:e}");
    assert!(rows.next().is_none());
}

#[path = "dlsodis/continuation.rs"]
mod continuation;
