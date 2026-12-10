use super::*;
use grtrans_transfer::odepack::{SolverError, SparseAllocation};

fn reduced_words(implicit: bool) -> [i32; 80] {
    let mut work = [0; 80];
    if implicit {
        work[30..40].copy_from_slice(&[1, 2, 3, 1, 2, 1, 2, 3, 2, 1]);
    } else {
        work[30..35].copy_from_slice(&[1, 2, 3, 2, 1]);
    }
    work
}

fn jac<const N: usize>(_: f64, _: &[f64; N], _: &[f64; N], m: &mut ImplicitMatrix<N>) {
    for j in 0..N {
        m.add(j, j, -1.);
    }
}

struct Run {
    implicit: bool,
    phase: u8,
    mf: usize,
}
type Output = Result<(usize, Vec<f64>), SolverError>;

impl Run {
    fn advance(&self, cap: usize, retry: Option<(usize, usize)>) -> Output {
        self.advance_with(cap, retry, &Decay(Cell::new(0)))
    }
    fn advance_with(&self, cap: usize, retry: Option<(usize, usize)>, decay: &Decay) -> Output {
        let options = Options::default();
        let method = if self.mf / 10 % 10 == 1 {
            Method::Adams
        } else {
            Method::Bdf
        };
        let moss = (self.mf / 100) as u8;
        let first = if !matches!(self.phase, 2 | 3) {
            0.3
        } else {
            0.15
        };
        let full = packed(self.implicit);
        let small = reduced_words(self.implicit);
        let limits = StepLimits {
            adams_order: 2,
            bdf_order: 2,
            ..Default::default()
        };
        if self.implicit {
            let source = || ImplicitSparseSource::<4>::from_iwork(&full, moss).unwrap();
            let start = if self.phase == 4 {
                SparseAllocation::with_real_words(source(), cap).with_initial_order(2)
            } else if !matches!(self.phase, 2 | 3) {
                SparseAllocation::with_real_words(source(), cap)
            } else {
                source().into()
            };
            let analytic = self.mf % 10 == 1;
            let callback = analytic.then_some(&jac::<4> as &ResidualJacobian<'_, 4>);
            let derivative = (self.phase != 0).then(|| INITIAL.map(|v| -v));
            let mut s = dlsodis(
                start, decay, callback, 0., INITIAL, derivative, first, RTOL, ATOL, options, method,
            )?;
            if matches!(self.phase, 2 | 3) {
                s.advance(first, Task::At)?;
                decay.0.set(0);
                if self.phase == 3 {
                    let src = ImplicitSparseSource::<2>::from_iwork(&small, moss).unwrap();
                    let mut smaller = s.reduce_dlsodis(
                        decay,
                        method,
                        SparseAllocation::with_real_words(src, cap),
                        analytic.then_some(&jac::<2> as &ResidualJacobian<'_, 2>),
                        options,
                        limits,
                    )?;
                    let y = smaller.advance(0.3, Task::At)?.1;
                    return Ok((smaller.dlsodis_workspace()?.real_words, y.to_vec()));
                }
                if let Some((short, expected)) = retry {
                    let accepted = (
                        s.solver().time(),
                        s.solver().steps(),
                        s.solver().order(),
                        s.solver().local_error().copied(),
                    );
                    let err = s
                        .reconfigure_dlsodis(
                            method,
                            SparseAllocation::with_real_words(source(), short),
                            callback,
                            options,
                            StepLimits::default(),
                        )
                        .unwrap_err();
                    assert!(
                        matches!(err,SolverError::SparseWorkspace{required,..} if required==expected)
                    );
                    assert_eq!(
                        accepted,
                        (
                            s.solver().time(),
                            s.solver().steps(),
                            s.solver().order(),
                            s.solver().local_error().copied()
                        )
                    );
                }
                s.reconfigure_dlsodis(
                    method,
                    SparseAllocation::with_real_words(source(), cap),
                    callback,
                    options,
                    StepLimits::default(),
                )?;
            }
            let y = s.advance(0.3, Task::At)?.1;
            Ok((s.dlsodis_workspace()?.real_words, y.to_vec()))
        } else {
            let corrector = [
                SparseCorrector::Functional,
                SparseCorrector::Analytic,
                SparseCorrector::Numerical,
                SparseCorrector::Diagonal,
            ][self.mf % 10];
            let source = || SparseSource::from_iwork::<4>(&full, moss, corrector, 0.).unwrap();
            let start = if self.phase == 4 {
                SparseAllocation::with_real_words(source(), cap).with_initial_order(2)
            } else if !matches!(self.phase, 2 | 3) {
                SparseAllocation::with_real_words(source(), cap)
            } else {
                source().into()
            };
            let mut s = dlsodes(
                decay, 0., INITIAL, first, RTOL, ATOL, options, method, corrector, start,
            )?;
            if matches!(self.phase, 2 | 3) {
                s.advance(decay, first, Task::At)?;
                decay.0.set(0);
                if self.phase == 3 {
                    let src = SparseSource::from_iwork::<2>(&small, moss, corrector, 0.).unwrap();
                    let mut smaller = s.reduce_dlsodes::<2>(
                        decay,
                        method,
                        corrector,
                        SparseAllocation::with_real_words(src, cap),
                        options,
                        limits,
                    )?;
                    let y = smaller.advance(decay, 0.3, Task::At)?.1;
                    return Ok((smaller.dlsodes_workspace()?.real_words, y.to_vec()));
                }
                if let Some((short, expected)) = retry {
                    let accepted = (s.time(), s.steps(), s.order(), s.local_error().copied());
                    let err = s
                        .reconfigure_dlsodes(
                            decay,
                            method,
                            corrector,
                            SparseAllocation::with_real_words(source(), short),
                            options,
                            StepLimits::default(),
                        )
                        .unwrap_err();
                    assert!(
                        matches!(err,SolverError::SparseWorkspace{required,..} if required==expected)
                    );
                    assert_eq!(
                        accepted,
                        (s.time(), s.steps(), s.order(), s.local_error().copied())
                    );
                }
                s.reconfigure_dlsodes(
                    decay,
                    method,
                    corrector,
                    SparseAllocation::with_real_words(source(), cap),
                    options,
                    StepLimits::default(),
                )?;
            }
            let y = s.advance(decay, 0.3, Task::At)?.1;
            Ok((s.dlsodes_workspace()?.real_words, y.to_vec()))
        }
    }
}

#[test]
fn full_real_work_arrays_match_both_native_drivers() {
    let mut count = 0;
    let mut rejected = 0;
    let mut states = 0;
    let mut worst = 0_f64;
    let mut retries = 0;
    let mut changed_returns = 0;
    let mut latest_rejection = None;
    for line in
        include_str!("../../../../reference/fixtures/fortran/sparse_real_workspace.txt").lines()
    {
        if let Some(rest) = line.strip_prefix("retry ") {
            let mut fields = rest.split_whitespace();
            let [driver, mf, short, required]: [usize; 4] =
                std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
            let expected = fields
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>();
            let run = Run {
                implicit: driver == 2,
                phase: 2,
                mf,
            };
            for attempt in [Some((short, required)), latest_rejection] {
                let (_, y) = run.advance(500, attempt).unwrap();
                for (a, b) in y.iter().zip(&expected) {
                    assert!((a - b).abs() < 5e-12);
                }
                retries += 1;
            }
            continue;
        }
        let mut fields = line.split_whitespace();
        let [driver, phase, mf, first, last, status, words, calls]: [i32; 8] =
            std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        let expected = fields
            .map(|v| v.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let run = Run {
            implicit: driver == 2,
            phase: phase as u8,
            mf: mf as usize,
        };
        for cap in first..=last {
            let decay = Decay(Cell::new(0));
            match run.advance_with(cap as usize, None, &decay) {
                Ok((need, y)) => {
                    assert_eq!((2, need), (status, words as usize), "{line}, LRW {cap}");
                    assert_eq!(y.len(), expected.len());
                    let mut changed = false;
                    for (&a, &b) in y.iter().zip(&expected) {
                        let delta = (a - b).abs();
                        worst = worst.max(delta);
                        // Native DLSODES can reuse old numeric factors when the
                        // matrix workspace moves on an ISTATE=3 continuation.
                        let refreshed =
                            driver == 1 && phase == 2 && matches!(mf, 21 | 22 | 221 | 222);
                        let tolerance = if refreshed { 3e-6 } else { 5e-12 };
                        assert!(delta < tolerance, "{line} LRW={cap}: {a} vs {b}");
                        changed |= delta >= 5e-12;
                        states += 1;
                    }
                    changed_returns += usize::from(changed);
                }
                Err(SolverError::SparseWorkspace { required, .. }) => {
                    assert_eq!(
                        (-3, required),
                        (status, words as usize),
                        "{line}, LRW {cap}"
                    );
                    assert_eq!(
                        decay.0.get(),
                        calls as usize,
                        "callback count {line}, LRW={cap}"
                    );
                    latest_rejection = Some((cap as usize, required));
                    rejected += 1;
                }
                Err(e) => panic!("{line}, LRW {cap}: {e}"),
            }
            count += 1;
        }
    }
    eprintln!(
        "{count} returns, {rejected} rejected, {states} components, max state difference {worst:e}"
    );
    eprintln!("changed returns {changed_returns}");
    assert_eq!((count, rejected, states, retries), (14842, 6112, 29940, 36));
}

#[test]
fn continued_states_match_fortran_with_numeric_refresh() {
    let mut worst = 0_f64;
    for line in
        include_str!("../../../../reference/fixtures/fortran/sparse_real_refresh.txt").lines()
    {
        let mut fields = line.split_whitespace();
        let [driver, phase, mf, first, last, status, _, _]: [usize; 8] =
            std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        assert_eq!((driver, phase, status), (1, 2, 2));
        let expected: State = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
        let run = Run {
            implicit: false,
            phase: 2,
            mf,
        };
        for cap in first..=last {
            let (_, y) = run.advance(cap, None).unwrap();
            for (actual, reference) in y.iter().zip(expected) {
                worst = worst.max((actual - reference).abs());
                assert!((actual - reference).abs() < 5e-12, "{line} LRW={cap}");
            }
        }
    }
    eprintln!("largest state difference on refreshed DLSODES continuations {worst:e}");
}
