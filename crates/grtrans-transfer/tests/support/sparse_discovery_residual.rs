use super::*;
use grtrans_transfer::odepack::{SolverError, SparseAllocation};

struct ProbeResidual {
    calls: Cell<usize>,
    fail_at: Cell<usize>,
    purpose: Cell<ResidualPurpose>,
    reason: ResidualError,
}

impl<const N: usize> ImplicitSystem<N> for ProbeResidual {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        purpose: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        self.calls.set(self.calls.get() + 1);
        self.purpose.set(purpose);
        if self.calls.get() == self.fail_at.get() {
            return Err(self.reason);
        }
        Ok(std::array::from_fn(|i| -y[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], m: &mut ImplicitMatrix<N>) {
        for j in 0..N {
            m.add(j, j, 1.);
        }
    }
}

fn jac<const N: usize>(_: f64, _: &[f64; N], _: &[f64; N], m: &mut ImplicitMatrix<N>) {
    for j in 0..N {
        m.add(j, j, -1.);
    }
}
fn source<const N: usize>(moss: u8) -> SparseAllocation<ImplicitSparseSource<'static, N>> {
    let mut words = vec![0; 30];
    words.extend(1..=N as i32 + 1);
    words.extend(1..=N as i32);
    SparseAllocation::dlsodis_work_arrays(words, 500, moss)
}

#[test]
fn discovery_errors_report_native_work_lengths_and_leave_history_usable() {
    let fixture =
        include_str!("../../../../reference/fixtures/fortran/sparse_discovery_residual.txt");
    let mut count = 0;
    for line in fixture.lines() {
        let fields: Vec<i32> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let [phase, mf, n, hit, ires, status, lrw, liw, calls, purpose] = fields[..] else {
            panic!("{line}")
        };
        let system = ProbeResidual {
            calls: Cell::new(0),
            fail_at: Cell::new(if phase < 2 { hit as usize } else { 0 }),
            reason: if ires == 2 {
                ResidualError::Stop
            } else {
                ResidualError::Retry
            },
            purpose: Cell::new(ResidualPurpose::Full),
        };
        let method = if mf / 10 % 10 == 1 {
            Method::Adams
        } else {
            Method::Bdf
        };
        let moss = (mf / 100) as u8;
        let analytic = mf % 10 == 1;
        let jac4 = analytic.then_some(&jac::<4> as &ResidualJacobian<'_, 4>);
        let options = Options::default();
        let start = dlsodis(
            source(moss),
            &system,
            jac4,
            0.,
            INITIAL,
            (phase != 0).then(|| INITIAL.map(|v| -v)),
            if phase < 2 { 0.3 } else { 0.15 },
            RTOL,
            ATOL,
            options,
            method,
        );
        let mut session = None;
        let error = if phase < 2 {
            start.err().unwrap()
        } else {
            let mut s = start.unwrap();
            s.advance(0.15, Task::At).unwrap();
            system.calls.set(0);
            system.fail_at.set(hit as usize);
            let failure = if n == 2 {
                let limits = StepLimits {
                    adams_order: 2,
                    bdf_order: 2,
                    ..Default::default()
                };
                let jac2 = analytic.then_some(&jac::<2> as &ResidualJacobian<'_, 2>);
                s.reduce_dlsodis(&system, method, source(moss), jac2, options, limits)
                    .err()
                    .unwrap()
            } else {
                s.reconfigure_dlsodis(method, source(moss), jac4, options, StepLimits::default())
                    .unwrap_err()
            };
            session = Some(s);
            failure
        };
        assert_eq!(status, -3);
        assert_eq!(
            error,
            SolverError::SparseDiscoveryResidual {
                reason: system.reason,
                column: (hit >= 2).then(|| (hit - 2) as usize),
                required_real: lrw as usize,
                required_integer: liw as usize,
            },
            "{line}"
        );
        assert_eq!(system.calls.get(), calls as usize, "{line}");
        assert_eq!(
            system.purpose.get(),
            if purpose == 1 {
                ResidualPurpose::Full
            } else {
                ResidualPurpose::Difference
            },
            "{line}"
        );
        if let Some(mut s) = session {
            system.fail_at.set(0);
            let (_, y) = s.advance(0.3, Task::At).unwrap();
            for (actual, initial) in y.into_iter().zip(INITIAL) {
                assert!((actual - initial * (-0.3_f64).exp()).abs() < 2e-5, "{line}");
            }
        }
        count += 1;
    }
    assert_eq!(count, 176);
}
