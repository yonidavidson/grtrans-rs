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
pub(super) fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
pub(super) fn norm<const N: usize>(a: &[f64; N], w: &[f64; N]) -> f64 {
    (a.iter().zip(w).map(|(x, y)| (x * y).powi(2)).sum::<f64>() / N as f64).sqrt()
}
// DNRM2 uses an unscaled sum in the ordinary range and rescales extreme terms.
pub(super) fn euclidean<const N: usize>(x: &[f64; N]) -> f64 {
    let mut sum = 0.;
    let mut largest = 0_f64;
    let mut normal = false;
    let mut large = false;
    for &v in x {
        let abs = v.abs();
        if !normal && abs > 8.232e-11 {
            sum = (sum * largest) * largest;
            normal = true;
        }
        if normal && !large && abs >= 1.304e19 / N as f64 {
            sum = (sum / v) / v;
            largest = abs;
            large = true;
        }
        if normal && !large {
            sum += v * v;
        } else if abs > largest {
            sum = 1. + sum * (largest / v).powi(2);
            largest = abs;
        } else if largest != 0. {
            sum += (v / largest).powi(2);
        }
    }
    if normal && !large {
        sum.sqrt()
    } else {
        largest * sum.sqrt()
    }
}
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
    pub(super) fn solve(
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
            let length = norm(&p, w);
            if length == 0. {
                return Err(PreconditionerError::Retry);
            }
            let inverse = 1. / length;
            let trial = std::array::from_fn(|i| self.y[i] + p[i] * inverse);
            let shifted = self.system.rhs(self.time, &trial);
            *self.calls += 1;
            let factor = self.hl * length;
            let a = std::array::from_fn(|i| p[i] - factor * (shifted[i] - self.rhs[i]));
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
