use grtrans_transfer::odepack::{ImplicitMatrix, ImplicitSystem, ResidualError, ResidualPurpose};
use std::cell::Cell;
pub const N: usize = 5;
pub struct Problem {
    pub dir: f64,
    pub algebraic: bool,
    pub signal: Cell<Option<ResidualError>>,
}

impl ImplicitSystem<N> for Problem {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        if let Some(e) = self.signal.get() {
            return Err(e);
        }
        let z = std::array::from_fn::<_, N, _>(|i| s[i] + self.dir * y[i]);
        let mut r = std::array::from_fn(|i| {
            let mut v = -(1. + y[i] / 32.) * z[i];
            if i + 1 < N {
                v -= 0.125 * z[i + 1];
            }
            if i > 0 {
                let k = 0.5 * (i + 1) as f64;
                v += 0.0625 * z[i - 1] + k * ((i + 1) as f64 / i as f64 * y[i - 1] - y[i]);
            }
            v
        });
        if self.algebraic {
            r[N - 1] = N as f64 / (N - 1) as f64 * y[N - 2] - y[N - 1];
        }
        Ok(r)
    }
    fn add_mass(&self, _: f64, y: &[f64; N], m: &mut ImplicitMatrix<N>) {
        for (i, &value) in y.iter().take(N - usize::from(self.algebraic)).enumerate() {
            m.add(i, i, 1. + value / 32.);
            if i + 1 < N {
                m.add(i, i + 1, 0.125);
            }
            if i > 0 {
                m.add(i, i - 1, -0.0625);
            }
        }
    }
}
impl Problem {
    pub fn jac(&self, _: f64, y: &[f64; N], s: &[f64; N], p: &mut ImplicitMatrix<N>) {
        for i in 0..N - usize::from(self.algebraic) {
            let mut diag = -self.dir * (1. + y[i] / 32.) - (s[i] + self.dir * y[i]) / 32.;
            if i + 1 < N {
                p.add(i, i + 1, -0.125 * self.dir);
            }
            if i > 0 {
                let k = 0.5 * (i + 1) as f64;
                p.add(
                    i,
                    i - 1,
                    0.0625 * self.dir + k * ((i + 1) as f64 / i as f64),
                );
                diag -= k;
            }
            p.add(i, i, diag);
        }
        if self.algebraic {
            p.add(N - 1, N - 2, N as f64 / (N - 1) as f64);
            p.add(N - 1, N - 1, -1.);
        }
    }
}
