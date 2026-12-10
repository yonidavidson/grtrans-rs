//! Incomplete orthogonalization (SPIOM) and scaled, preconditioned GMRES.
use super::{
    linear::{dot, euclidean, Linear},
    KrylovMethod, PreconditionerError, Preconditioning, SolveSide,
};

// Hessenberg storage is column-major. Each appended column is transformed
// using the prior columns' rotations (QR) or adjacent row pivots (LU).
fn rotate_column(h: &mut [f64], rotations: &mut Vec<(f64, f64)>, k: usize) {
    for (i, &(c, s)) in rotations.iter().enumerate() {
        let (x, y) = (h[i], h[i + 1]);
        h[i] = c * x - s * y;
        h[i + 1] = s * x + c * y;
    }
    let (x, y) = (h[k], h[k + 1]);
    let (c, s) = if y == 0. {
        (1., 0.)
    } else if y.abs() >= x.abs() {
        let t = x / y;
        let s = -1. / (1. + t * t).sqrt();
        (-s * t, s)
    } else {
        let t = y / x;
        let c = 1. / (1. + t * t).sqrt();
        (c, -c * t)
    };
    rotations.push((c, s));
    h[k] = c * x - s * y;
}

fn factor_column(h: &mut [Vec<f64>], pivots: &mut [usize], k: usize) {
    if k == 0 {
        pivots[0] = 0;
        return;
    }
    let (old, new) = h.split_at_mut(k);
    let col = &mut new[0];
    for i in 0..k - 1 {
        let pivot = pivots[i];
        let v = col[pivot];
        col.swap(pivot, i);
        col[i + 1] += old[i][i + 1] * v;
    }
    let prev = &mut old[k - 1];
    let i = if prev[k].abs() > prev[k - 1].abs() {
        k
    } else {
        k - 1
    };
    pivots[k - 1] = i;
    if prev[i] != 0. {
        prev.swap(i, k - 1);
        prev[k] *= -1. / prev[k - 1];
        let v = col[i];
        col.swap(i, k - 1);
        col[k] += v * prev[k];
    }
    pivots[k] = k;
}

fn orthogonalize<const N: usize>(
    v: &mut [f64; N],
    basis: &[[f64; N]],
    col: &mut [f64],
    window: usize,
) -> f64 {
    let initial = euclidean(v);
    let start = basis.len().saturating_sub(window);
    for i in start..basis.len() {
        col[i] = dot(&basis[i], v);
        super::super::blas::daxpy(N, -col[i], &basis[i], 1, v, 1)
            .expect("unit-stride arrays have N entries");
    }
    let length = euclidean(v);
    if initial + 0.001 * length != initial {
        return length;
    }
    let mut removed = 0.;
    for i in start..basis.len() {
        let factor = -dot(&basis[i], v);
        if col[i] + 0.001 * factor == col[i] {
            continue;
        }
        col[i] -= factor;
        super::super::blas::daxpy(N, factor, &basis[i], 1, v, 1)
            .expect("unit-stride arrays have N entries");
        removed += factor * factor;
    }
    if removed == 0. {
        length
    } else {
        (length * length - removed).max(0.).sqrt()
    }
}

impl<const N: usize> Linear<'_, N> {
    pub(super) fn arnoldi(
        &mut self,
        mut b: [f64; N],
        w: &[f64; N],
        mut delta: f64,
        m: usize,
    ) -> Result<[f64; N], PreconditionerError> {
        let scale = 1. / f64::from((N as f32).sqrt());
        let weights = w.map(|v| v * scale);
        let mut first = std::array::from_fn(|i| b[i] * weights[i]);
        let original = euclidean(&first);
        if original <= delta {
            return Ok(if m == 0 { b } else { [0.; N] });
        }
        let mode = self.opts.preconditioning;
        let mut bnorm = original;
        if matches!(mode, Preconditioning::Left | Preconditioning::Both) {
            self.pre(SolveSide::Left, &mut b)?;
            first = std::array::from_fn(|i| b[i] * weights[i]);
            bnorm = euclidean(&first);
            delta *= bnorm / original;
        }
        if bnorm == 0. {
            return Err(PreconditionerError::Retry);
        }
        let max = self.opts.max_dimension;
        let window = self.opts.orthogonalization_window;
        let gmres = self.opts.iteration == KrylovMethod::Gmres;
        let mut basis = vec![first.map(|v| v * (1. / bnorm))];
        let mut h = Vec::with_capacity(max);
        let mut rotations = Vec::with_capacity(max);
        let mut pivots = vec![0; max];
        let mut dl = [0.; N];
        let mut prod = 1.;
        for k in 0..max {
            self.stats.linear_iterations += 1;
            let mut v = self.atv(&basis[k], &weights)?;
            let mut col = vec![0.; k + 2];
            let length = orthogonalize(&mut v, &basis, &mut col, window);
            col[k + 1] = length;
            h.push(col);
            let rho = if gmres {
                rotate_column(&mut h[k], &mut rotations, k);
                if h[k][k] == 0. {
                    return Err(PreconditionerError::Retry);
                }
                let (c, s) = rotations[k];
                prod *= s;
                let mut rho = (prod * bnorm).abs();
                if k >= window {
                    if length == 0. {
                        return Err(PreconditionerError::Retry);
                    }
                    if k == window {
                        dl = basis[0];
                        for i in 0..window {
                            let (ci, si) = rotations[i];
                            for j in 0..N {
                                dl[j] = si * dl[j] + ci * basis[i + 1][j];
                            }
                        }
                    }
                    for j in 0..N {
                        dl[j] = s * dl[j] + (c / length) * v[j];
                    }
                    rho *= euclidean(&dl);
                }
                rho
            } else {
                factor_column(&mut h, &mut pivots, k);
                if k > 0 && pivots[k - 1] == k - 1 {
                    prod *= h[k - 1][k];
                }
                if h[k][k] == 0. {
                    if length == 0. || k + 1 == max {
                        return Err(PreconditionerError::Retry);
                    }
                    f64::INFINITY
                } else {
                    bnorm * length * (prod / h[k][k]).abs()
                }
            };
            if rho <= delta {
                break;
            }
            if k + 1 == max {
                if rho <= 1. || (m == 0 && rho <= bnorm) {
                    self.stats.linear_failures += 1;
                    break;
                }
                return Err(PreconditionerError::Retry);
            }
            if length == 0. {
                return Err(PreconditionerError::Retry);
            }
            basis.push(v.map(|x| x * (1. / length)));
        }
        let n = h.len();
        let mut coeff = vec![0.; n + 1];
        coeff[0] = bnorm;
        if gmres {
            for (i, &(c, s)) in rotations.iter().enumerate() {
                let (x, y) = (coeff[i], coeff[i + 1]);
                coeff[i] = c * x - s * y;
                coeff[i + 1] = s * x + c * y;
            }
        } else {
            for i in 0..n - 1 {
                let value = coeff[pivots[i]];
                coeff.swap(i, pivots[i]);
                coeff[i + 1] += value * h[i][i + 1];
            }
        }
        for k in (0..n).rev() {
            coeff[k] /= h[k][k];
            let value = coeff[k];
            for j in 0..k {
                coeff[j] -= value * h[k][j];
            }
        }
        let mut x = [0.; N];
        for i in 0..n {
            for j in 0..N {
                x[j] += coeff[i] * basis[i][j];
            }
        }
        for j in 0..N {
            x[j] /= weights[j];
        }
        if matches!(mode, Preconditioning::Right | Preconditioning::Both) {
            self.pre(SolveSide::Right, &mut x)?;
        }
        Ok(x)
    }
}
