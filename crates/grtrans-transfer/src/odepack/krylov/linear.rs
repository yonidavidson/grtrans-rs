//! Matrix-free products, preconditioning and the two CG variants in DSOLPK.
use super::{
    KrylovMethod, KrylovOptions, KrylovStats, KrylovSystem, PreconditionerError, Preconditioning,
    SolveSide,
};
pub(super) struct Linear<'a, const N: usize> {
    pub system: &'a dyn KrylovSystem<N>,
    pub time: f64,
    pub y: &'a [f64; N],
    pub rhs: &'a [f64; N],
    pub hl: f64,
    pub opts: KrylovOptions,
    pub calls: &'a mut usize,
    pub stats: &'a mut KrylovStats,
}
use super::super::blas::{dot, euclidean};
pub(super) use super::super::norms::dvnorm as norm;
impl<const N: usize> Linear<'_, N> {
    pub(super) fn pre(
        &mut self,
        side: SolveSide,
        b: &mut [f64; N],
    ) -> Result<(), PreconditionerError> {
        self.stats.preconditioner_solves += 1;
        self.system
            .precondition(self.time, self.y, self.rhs, self.hl, side, b)
    }
    /// DSOLPK updates its counters even if an iterative solve must be retried.
    pub(super) fn solve(
        &mut self,
        b: [f64; N],
        w: &[f64; N],
        delta: f64,
        m: usize,
    ) -> Result<[f64; N], PreconditionerError> {
        self.stats.nonlinear_iterations += 1;
        let result = self.solve_inner(b, w, delta, m);
        if result.is_err() {
            self.stats.linear_failures += 1;
        }
        result
    }
    fn solve_inner(
        &mut self,
        b: [f64; N],
        w: &[f64; N],
        delta: f64,
        m: usize,
    ) -> Result<[f64; N], PreconditionerError> {
        if matches!(self.opts.iteration, KrylovMethod::Iom | KrylovMethod::Gmres) {
            return self.arnoldi(b, w, delta, m);
        }
        let initial = norm(&b, w);
        if initial <= delta {
            return Ok(if m == 0 { b } else { [0.; N] });
        }
        if self.opts.iteration == KrylovMethod::User {
            let mut x = b;
            self.pre(SolveSide::Direct, &mut x)?;
            return Ok(x);
        }
        let mut r = b;
        let mut x = [0.; N];
        let mut p = [0.; N];
        let mut prior = 0.;
        let mut residual = initial;
        let scaled = self.opts.iteration == KrylovMethod::ScaledCg;
        let inner = |a: &[f64; N], b: &[f64; N]| {
            if scaled {
                (0..N).map(|i| a[i] * b[i] * w[i].powi(2)).sum()
            } else {
                dot(a, b)
            }
        };
        for k in 0..self.opts.max_dimension {
            self.stats.linear_iterations += 1;
            let mut z = r;
            if self.opts.preconditioning != Preconditioning::None {
                self.pre(SolveSide::Combined, &mut z)?;
            }
            let product = inner(&z, &r);
            if k == 0 {
                p = z;
            } else {
                if prior == 0. {
                    return Err(PreconditionerError::Retry);
                }
                let beta = product / prior;
                for i in 0..N {
                    p[i] = z[i] + beta * p[i];
                }
            }
            let a = self.atp(&p, w)?;
            let denom = inner(&p, &a);
            if denom == 0. {
                return Err(PreconditionerError::Retry);
            }
            let alpha = product / denom;
            for i in 0..N {
                x[i] += alpha * p[i];
                r[i] -= alpha * a[i];
            }
            residual = norm(&r, w);
            if residual <= delta {
                return Ok(x);
            }
            prior = product;
        }
        if residual <= 1. || (m == 0 && residual <= initial) {
            self.stats.linear_failures += 1;
            Ok(x)
        } else {
            Err(PreconditionerError::Retry)
        }
    }

    pub(super) fn atp(
        &mut self,
        p: &[f64; N],
        w: &[f64; N],
    ) -> Result<[f64; N], PreconditionerError> {
        let length = norm(p, w);
        if length == 0. {
            return Err(PreconditionerError::Retry);
        }
        let inverse = 1. / length;
        let trial = std::array::from_fn(|i| self.y[i] + p[i] * inverse);
        let shifted = self.system.rhs(self.time, &trial);
        *self.calls += 1;
        let factor = self.hl * length;
        Ok(std::array::from_fn(|i| {
            p[i] - factor * (shifted[i] - self.rhs[i])
        }))
    }

    pub(super) fn atv(
        &mut self,
        v: &[f64; N],
        weights: &[f64; N],
    ) -> Result<[f64; N], PreconditionerError> {
        let mode = self.opts.preconditioning;
        let mut raw = std::array::from_fn(|i| v[i] / weights[i]);
        let mut scale = 1.;
        let mut inverse = 1.;
        if matches!(mode, Preconditioning::Right | Preconditioning::Both) {
            self.pre(SolveSide::Right, &mut raw)?;
            scale = euclidean(&std::array::from_fn::<_, N, _>(|i| raw[i] * weights[i]));
            if scale == 0. {
                return Err(PreconditionerError::Retry);
            }
            inverse = 1. / scale;
        }
        let trial = std::array::from_fn(|i| self.y[i] + raw[i] * inverse);
        let shifted = self.system.rhs(self.time, &trial);
        *self.calls += 1;
        let factor = self.hl * scale;
        let mut z = std::array::from_fn(|i| raw[i] - factor * (shifted[i] - self.rhs[i]));
        if matches!(mode, Preconditioning::Left | Preconditioning::Both) {
            self.pre(SolveSide::Left, &mut z)?;
        }
        Ok(std::array::from_fn(|i| z[i] * weights[i]))
    }
}
