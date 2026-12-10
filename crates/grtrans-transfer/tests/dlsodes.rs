use grtrans_transfer::odepack::{
    dlsodes, Method, Options, SparseCorrector, SparsePattern, SparseSource, System, Task,
};
const N: usize = 8;
struct Problem(f64, usize);
fn coupling(i: usize, j: usize, pattern: usize) -> f64 {
    let i = i + 1;
    let j = j + 1;
    if i == j {
        -((i * i) as f64) / 3.
    } else if (3 * i + 5 * j + i * j + pattern) % 7 < 2 {
        ((3 * i + j) % 5 + 1) as f64 / 8.
    } else {
        0.
    }
}
impl<const N: usize> System<N> for Problem {
    fn rhs(&self, _: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            y.iter()
                .enumerate()
                .fold(0., |v, (j, &x)| v + self.0 * coupling(i, j, self.1) * x)
        })
    }
    fn sparse_jacobian_column(&self, _: f64, _: &[f64; N], j: usize) -> Option<[f64; N]> {
        Some(std::array::from_fn(|i| self.0 * coupling(i, j, self.1)))
    }
}
#[test]
fn agrees_with_original_sparse_driver() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/dlsodes.txt").lines();
    let mut worst = 0_f64;
    for dir in [-1., 1.] {
        let system = Problem(dir, 0);
        for (m, method) in [(1, Method::Adams), (2, Method::Bdf)] {
            for moss in 0..3 {
                for (it, corrector) in [
                    SparseCorrector::Functional,
                    SparseCorrector::Analytic,
                    SparseCorrector::Numerical,
                    SparseCorrector::Diagonal,
                ]
                .into_iter()
                .enumerate()
                {
                    if moss > 0 && (it == 0 || it == 3) {
                        continue;
                    }
                    let source = match moss {
                        0 => SparseSource::Supplied(
                            SparsePattern::new(
                                (0..N)
                                    .map(|j| {
                                        (0..N)
                                            .filter(|&i| i != j && coupling(i, j, 0) != 0.)
                                            .collect()
                                    })
                                    .collect(),
                            )
                            .unwrap(),
                        ),
                        1 => SparseSource::Jacobian { threshold: 0. },
                        _ => SparseSource::Differences { threshold: 0. },
                    };
                    let mf = 100 * moss + 10 * m + it;
                    let mut solver = dlsodes(
                        &system,
                        0.,
                        std::array::from_fn(|i| (i + 1) as f64 / 3.),
                        dir * 0.03,
                        [1e-7; N],
                        [1e-10; N],
                        Options {
                            max_steps: 5000,
                            ..Options::default()
                        },
                        method,
                        corrector,
                        source,
                    )
                    .unwrap();
                    for (k, t) in [0.03, 0.4, 1.7, 5.].into_iter().enumerate() {
                        let row: Vec<f64> = rows
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|s| s.parse().unwrap())
                            .collect();
                        assert_eq!(row[..3], [dir, mf as f64, (k + 1) as f64]);
                        let (time, y) = solver.advance(&system, dir * t, Task::At).unwrap();
                        assert_eq!(time, row[3]);
                        for (v, r) in y.iter().zip(&row[4..12]) {
                            assert!(v.is_finite());
                            worst = worst.max((v - r).abs());
                        }
                        let (rhs, jac) = solver.evaluations();
                        let s = solver.sparse_stats().unwrap_or_default();
                        let counters = [
                            solver.steps(),
                            rhs,
                            jac,
                            solver.last_order(),
                            solver.order(),
                            s.nonzeros,
                            s.groups,
                            s.factorizations,
                            s.lower_nonzeros,
                            s.upper_nonzeros,
                        ]
                        .map(|v| v as f64);
                        assert_eq!(
                            counters,
                            row[12..],
                            "solver statistics for direction {dir}, MF={mf}, return {}",
                            k + 1
                        );
                    }
                }
            }
        }
    }
    assert!(worst < 1e-8, "maximum absolute state error {worst:e}");
    assert!(rows.next().is_none());
}

#[path = "dlsodes/continuation.rs"]
mod continuation;
