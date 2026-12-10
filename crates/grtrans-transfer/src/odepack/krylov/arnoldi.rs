//! Incomplete orthogonalization (SPIOM) and scaled, preconditioned GMRES.
use super::{linear::Linear, KrylovMethod, PreconditionerError, Preconditioning, SolveSide};

use super::super::blas::euclidean;
use super::super::hessenberg::{dorthog, eliminate, finish_lu_column, qr_column, rotate};

fn factor_column(h: &mut [Vec<f64>], pivots: &mut [usize], k: usize) {
    if k > 0 {
        let (old, new) = h.split_at_mut(k);
        let col = &mut new[0];
        for i in 0..k - 1 {
            eliminate(col, i, pivots[i], old[i][i + 1]);
        }
        pivots[k - 1] = finish_lu_column(&mut old[k - 1], col, k - 1);
    }
    pivots[k] = k;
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
            let length = dorthog(&mut v, &basis, &mut col, window)
                .expect("one coefficient for each basis vector");
            col[k + 1] = length;
            h.push(col);
            let rho = if gmres {
                rotations.push(qr_column(&mut h[k], &rotations));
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
            for (i, &rotation) in rotations.iter().enumerate() {
                rotate(&mut coeff, i, rotation);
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
