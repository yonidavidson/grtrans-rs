use grtrans_transfer::odepack::{
    dlsodes, dlsodis, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem, Method, Options,
    ResidualError, ResidualJacobian, ResidualPurpose, SparseCorrector, SparseInputError,
    SparseSource, StepLimits, System, Task,
};
use std::cell::Cell;

type State = [f64; 4];
const INITIAL: State = [1., -2., 3., -4.];
const RTOL: State = [1e-6; 4];
const ATOL: State = [1e-8; 4];
struct Decay(Cell<usize>);

impl<const N: usize> System<N> for Decay {
    fn rhs(&self, _: f64, y: &[f64; N]) -> [f64; N] {
        self.0.set(self.0.get() + 1);
        y.map(|v| -v)
    }
    fn sparse_jacobian_column(&self, _: f64, _: &[f64; N], j: usize) -> Option<[f64; N]> {
        let mut column = [0.; N];
        column[j] = -1.;
        Some(column)
    }
}
impl<const N: usize> ImplicitSystem<N> for Decay {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        self.0.set(self.0.get() + 1);
        Ok(std::array::from_fn(|i| -y[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], m: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            m.add(i, i, 1.);
        }
    }
}

fn packed(implicit: bool) -> [i32; 80] {
    let mut words = [0; 80];
    if implicit {
        words[30..41].copy_from_slice(&[1, 3, 4, 5, 7, 2, 1, 2, 3, 1, 4]);
        words[41..50].copy_from_slice(&[1, 1, 3, 3, 5, 4, 1, 1, 3]);
    } else {
        words[30..40].copy_from_slice(&[1, 2, 4, 4, 6, 2, 4, 1, 1, 3]);
    }
    words
}

struct Probe {
    implicit: bool,
    continued: bool,
    mf: usize,
}

impl Probe {
    fn run(&self, budget: usize) -> (Result<usize, SparseInputError>, usize, State) {
        let work = packed(self.implicit);
        let moss = (self.mf / 100) as u8;
        let method = if self.mf / 10 % 10 == 1 {
            Method::Adams
        } else {
            Method::Bdf
        };
        let options = Options::default();
        let limits = StepLimits::default();
        let decay = Decay(Cell::new(0));
        let mut y = INITIAL;
        let result = if self.implicit {
            let jac = |_: f64, _: &State, _: &State, m: &mut ImplicitMatrix<4>| {
                for i in 0..4 {
                    m.add(i, i, -1.);
                }
            };
            let jac = (self.mf % 10 == 1).then_some(&jac as &ResidualJacobian<'_, 4>);
            let source = |w: &[i32]| ImplicitSparseSource::<4>::from_iwork(w, moss);
            let init = |src, target| {
                dlsodis(
                    src,
                    &decay,
                    jac,
                    0.,
                    INITIAL,
                    Some(INITIAL.map(|v| -v)),
                    target,
                    RTOL,
                    ATOL,
                    options,
                    method,
                )
                .unwrap()
            };
            let mut session = self.continued.then(|| {
                let mut s = init(source(&work).unwrap(), 0.15);
                y = s.advance(0.15, Task::At).unwrap().1;
                s
            });
            decay.0.set(0);
            source(&work[..budget]).map(|src| {
                let mut s = match session.take() {
                    Some(mut s) => {
                        s.reconfigure_dlsodis(method, src, jac, options, limits)
                            .unwrap();
                        s
                    }
                    None => init(src, 0.3),
                };
                y = s.advance(0.3, Task::At).unwrap().1;
                s.dlsodis_workspace().unwrap().integer_words
            })
        } else {
            let corrector = [
                SparseCorrector::Functional,
                SparseCorrector::Analytic,
                SparseCorrector::Numerical,
                SparseCorrector::Diagonal,
            ][self.mf % 10];
            let source = |w: &[i32]| SparseSource::from_iwork::<4>(w, moss, corrector, 0.);
            let init = |src, target| {
                dlsodes(
                    &decay, 0., INITIAL, target, RTOL, ATOL, options, method, corrector, src,
                )
                .unwrap()
            };
            let mut session = self.continued.then(|| {
                let mut s = init(source(&work).unwrap(), 0.15);
                y = s.advance(&decay, 0.15, Task::At).unwrap().1;
                s
            });
            decay.0.set(0);
            source(&work[..budget]).map(|src| {
                let mut s = match session.take() {
                    Some(mut s) => {
                        s.reconfigure_dlsodes(&decay, method, corrector, src, options, limits)
                            .unwrap();
                        s
                    }
                    None => init(src, 0.3),
                };
                y = s.advance(&decay, 0.3, Task::At).unwrap().1;
                s.dlsodes_workspace().unwrap().integer_words
            })
        };
        (result, decay.0.get(), y)
    }
}

#[test]
fn packed_integer_inputs_match_native_initial_and_continuation_returns() {
    let mut count = 0;
    let mut rejected = 0;
    let mut worst = 0_f64;
    for line in include_str!("../../../reference/fixtures/fortran/sparse_integer_input.txt").lines()
    {
        let mut fields = line.split_whitespace();
        let [driver, phase, mf, first, last, status, words, calls, n]: [i32; 9] =
            std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        assert_eq!(n, 4);
        let expected: State = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        assert!(fields.next().is_none());
        let probe = Probe {
            implicit: driver == 2,
            continued: phase == 2,
            mf: mf as usize,
        };
        for li in first..=last {
            let (result, used, y) = probe.run(li as usize);
            let expected_result = match status {
                -3 => {
                    rejected += 1;
                    Err(SparseInputError::Short {
                        supplied: li as usize,
                        required: words as usize,
                    })
                }
                2 => Ok(words as usize),
                _ => panic!("unexpected native status {status}"),
            };
            assert_eq!(result, expected_result, "{line}, LIW={li}");
            // DLSODES refreshes the numeric factorization after ISTATE=3.
            // One additional RHS evaluation per column group can be required.
            if driver == 1 && phase == 2 && status == 2 && mf % 10 == 2 {
                assert!(
                    (calls as usize..=calls as usize + 4).contains(&used),
                    "{line}, LIW={li}"
                );
            } else {
                assert_eq!(used, calls as usize, "callback count for {line}, LIW={li}");
            }
            for (a, b) in y.into_iter().zip(expected) {
                worst = worst.max((a - b).abs());
                assert!((a - b).abs() < 5e-12, "{line}, LIW={li}: {a} vs {b}");
            }
            count += 1;
        }
    }
    eprintln!("{count} probes, {rejected} rejected, largest state discrepancy {worst:e}");
    assert_eq!((count, rejected), (1476, 568));
}

#[test]
fn malformed_descriptors_return_errors_and_unused_words_are_ignored() {
    let decode = |w: &[i32]| SparseSource::from_iwork::<4>(w, 0, SparseCorrector::Analytic, 0.);
    for (index, value) in [(30, 0), (32, 1), (35, -1), (35, 5), (37, 4)] {
        let mut bad = packed(false);
        bad[index] = value;
        assert_eq!(decode(&bad).err(), Some(SparseInputError::InvalidInput));
    }
    assert_eq!(
        decode(&[]).err(),
        Some(SparseInputError::Short {
            supplied: 0,
            required: 35
        })
    );
    let mut work = packed(false);
    work[40..].fill(-1);
    assert!(decode(&work).is_ok());
    let mut implicit = packed(true);
    implicit[41] = 0;
    assert_eq!(
        ImplicitSparseSource::<4>::from_iwork(&implicit, 0).err(),
        Some(SparseInputError::InvalidInput)
    );
    assert!(ImplicitSparseSource::<4>::from_iwork(&implicit, 3).is_ok());
}

#[path = "support/sparse_real_workspace.rs"]
mod real_workspace;

#[path = "support/sparse_discovery_residual.rs"]
mod discovery_residual;
