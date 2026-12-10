use grtrans_transfer::odepack::{
    dlsoibt, ImplicitMatrix, ImplicitSystem, Method, Options, ResidualError, ResidualPurpose,
    SolverError, Task,
};

struct BlockProblem {
    size: usize,
    dir: f64,
}
impl BlockProblem {
    fn mass(&self, n: usize, i: usize, j: usize) -> f64 {
        let m = self.size;
        let (bi, bj) = (i / m, j / m);
        let last = n / m - 1;
        if bi.abs_diff(bj) > 1 && !(bi == 0 && bj == 2 || bi == last && bj == last - 2) {
            return 0.;
        }
        let mut pivot = i % m;
        if m > 1 && pivot < 2 {
            pivot = 1 - pivot;
        }
        let entry = (((3 * (i + 1) + 2 * (j + 1)) % 11) as f64 - 5.) / 128.;
        if bi == bj && pivot == j % m {
            entry + 2.
        } else {
            entry
        }
    }
    fn fill<const N: usize>(&self, p: &mut ImplicitMatrix<N>, jac: bool) {
        for i in 0..N {
            for j in 0..N {
                let value = self.mass(N, i, j);
                if value != 0. {
                    p.add(
                        i,
                        j,
                        if jac {
                            -value * self.dir * (1. + (j + 1) as f64 / 8.)
                        } else {
                            value
                        },
                    );
                }
            }
        }
    }
}
impl<const N: usize> ImplicitSystem<N> for BlockProblem {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        Ok(std::array::from_fn(|i| {
            (0..N).fold(0., |sum, j| {
                sum - self.mass(N, i, j) * (s[j] + self.dir * (1. + (j + 1) as f64 / 8.) * y[j])
            })
        }))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], p: &mut ImplicitMatrix<N>) {
        self.fill(p, false);
    }
}

fn compare<const N: usize>(rows: &mut std::str::Lines<'_>, size: usize) {
    let mut worst: f64 = 0.;
    for dir in [-1., 1.] {
        let problem = BlockProblem { size, dir };
        let jac =
            |_: f64, _: &[f64; N], _: &[f64; N], p: &mut ImplicitMatrix<N>| problem.fill(p, true);
        for initial in [false, true] {
            for (mi, method) in [(1, Method::Adams), (2, Method::Bdf)] {
                for mode in [1, 2] {
                    let y = std::array::from_fn(|i| (i + 1) as f64 / 4.);
                    let s = initial
                        .then(|| std::array::from_fn(|i| -dir * (1. + (i + 1) as f64 / 8.) * y[i]));
                    let mut solver = dlsoibt(
                        size,
                        &problem,
                        if mode == 1 { Some(&jac) } else { None },
                        0.,
                        y,
                        s,
                        dir * 0.08,
                        [1e-7; N],
                        [1e-9; N],
                        Options::default(),
                        method,
                    )
                    .unwrap();
                    for (k, target) in [0.08, 0.6, 1.4].into_iter().enumerate() {
                        let row: Vec<f64> = rows
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|s| s.parse().unwrap())
                            .collect();
                        assert_eq!(
                            row[..5],
                            [
                                size as f64,
                                dir,
                                f64::from(u8::from(initial)),
                                (10 * mi + mode) as f64,
                                (k + 1) as f64
                            ]
                        );
                        let (t, y) = solver.advance(dir * target, Task::At).unwrap();
                        assert_eq!(t, row[5]);
                        for (v, reference) in y.iter().zip(&row[6..]) {
                            assert!(v.is_finite());
                            worst = worst.max((v - reference).abs());
                        }
                        let s = solver.solver();
                        let (nres, njac) = s.evaluations();
                        let actual =
                            [s.steps(), nres, njac, s.last_order(), s.order()].map(|v| v as f64);
                        assert_eq!(
                            actual,
                            row[6 + N..],
                            "statistics {size} {dir} {initial} {mi}{mode} {k}"
                        );
                    }
                }
            }
        }
    }
    assert!(
        worst < 1e-8,
        "block size {size}: maximum absolute state error {worst:e}"
    );
}
#[test]
fn agrees_with_original_block_driver() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsoibt.txt").lines();
    compare::<4>(&mut rows, 1);
    compare::<10>(&mut rows, 2);
    compare::<12>(&mut rows, 3);
    assert!(rows.next().is_none());
}
#[test]
fn rejects_invalid_block_dimensions() {
    let problem = BlockProblem { size: 1, dir: 1. };
    for size in [0, 2, 3, 5] {
        assert_eq!(
            dlsoibt(
                size,
                &problem,
                None,
                0.,
                [1.; 4],
                None,
                1.,
                [1e-6; 4],
                [1e-9; 4],
                Options::default(),
                Method::Bdf
            )
            .err(),
            Some(SolverError::InvalidInput)
        );
    }
}
