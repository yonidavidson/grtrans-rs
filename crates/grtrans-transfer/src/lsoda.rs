//! LSODA transfer dispatch, including the sample convention of radtrans_aux.
use crate::odepack::{self, System};

struct Transfer<'a, const N: usize> {
    s: &'a [f64],
    emission: &'a [[f64; N]],
    opacity: &'a [[[f64; N]; N]],
}

fn samples(s: &[f64], lambda: f64) -> (usize, usize, f64) {
    // radtrans_aux hunts the ascending reversed coordinate array, then
    // interpolates values using the next index on the original grid.
    let i = s.partition_point(|&v| v > lambda).clamp(1, s.len() - 1);
    let weight = (lambda - s[i]) / (s[i - 1] - s[i]);
    (i, (i + 1).min(s.len() - 1), weight)
}

impl<const N: usize> System<N> for Transfer<'_, N> {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        let (i, k, w) = samples(self.s, t);
        std::array::from_fn(|r| {
            let j = (1.0 - w) * self.emission[i][r] + w * self.emission[k][r];
            let mut loss = 0.0;
            for (c, &value) in y.iter().enumerate() {
                loss += ((1.0 - w) * self.opacity[i][r][c] + w * self.opacity[k][r][c]) * value;
            }
            j - loss
        })
    }
    fn jacobian(&self, t: f64, _y: &[f64; N]) -> Option<[[f64; N]; N]> {
        let (i, k, w) = samples(self.s, t);
        Some(std::array::from_fn(|r| {
            std::array::from_fn(|c| {
                -((1.0 - w) * self.opacity[i][r][c] + w * self.opacity[k][r][c])
            })
        }))
    }
}
fn solve_ray<const N: usize>(
    system: &impl System<N>,
    s: &[f64],
    emission: &[[f64; N]],
    tau: &[f64],
    initial: [f64; N],
    atol: f64,
    rtol: f64,
    hmax: f64,
) -> (Vec<[f64; N]>, usize) {
    let n = s.len();
    let mut result = vec![[0.0; N]; n];
    if n == 0 {
        return (result, 0);
    }
    if n == 1 {
        result[0] = emission[0];
        return (result, 1);
    }
    let cutoff = tau.iter().position(|&v| v > 10.0).unwrap_or(n - 1);
    let first = emission.iter().position(|v| v[0] != 0.0).unwrap_or(0);
    let last = emission[..=cutoff]
        .iter()
        .rposition(|v| v[0] != 0.0)
        .unwrap_or(n - 1);
    if first <= last {
        result[first] = initial;
        if first < last {
            let times: Vec<_> = s[first..=last].iter().rev().copied().collect();
            if !odepack::solve(system, &times, &mut result[first..=last], atol, rtol, hmax) {
                result.fill([0.0; N]);
            }
        }
    }
    (result, last + 1)
}

pub fn integrate_lsoda(
    s: &[f64],
    j: &[[f64; 4]],
    a: &[[f64; 4]],
    rho: &[[f64; 3]],
    tau: &[f64],
    atol: f64,
    rtol: f64,
    hmax: f64,
) -> (Vec<[f64; 4]>, usize) {
    let opacity: Vec<_> = a
        .iter()
        .zip(rho)
        .map(|(a, r)| crate::opacity_matrix(a, r))
        .collect();
    let transfer = Transfer {
        s,
        emission: j,
        opacity: &opacity,
    };
    solve_ray(&transfer, s, j, tau, [0.; 4], atol, rtol, hmax)
}

pub fn integrate_lsoda_scalar(
    s: &[f64],
    j: &[f64],
    k: &[f64],
    tau: &[f64],
    atol: f64,
    rtol: f64,
    hmax: f64,
) -> (Vec<f64>, usize) {
    let emission: Vec<_> = j.iter().map(|&x| [x]).collect();
    let opacity: Vec<_> = k.iter().map(|&x| [[x]]).collect();
    let transfer = Transfer {
        s,
        emission: &emission,
        opacity: &opacity,
    };
    let (intensity, n) = solve_ray(&transfer, s, &emission, tau, [0.], atol, rtol, hmax);
    (intensity.into_iter().map(|v| v[0]).collect(), n)
}

// Experimental spherical Stokes equations in radtrans_integrate.f90.
// The solver evolves intensity, polarized amplitude, azimuth and polar angle.
struct Spherical<'a> {
    s: &'a [f64],
    emission: &'a [[f64; 4]],
    opacity: &'a [[f64; 7]],
}

impl Spherical<'_> {
    fn coefficients(&self, t: f64) -> ([f64; 4], [f64; 7]) {
        let (i, k, w) = samples(self.s, t);
        (
            std::array::from_fn(|q| (1.0 - w) * self.emission[i][q] + w * self.emission[k][q]),
            std::array::from_fn(|q| (1.0 - w) * self.opacity[i][q] + w * self.opacity[k][q]),
        )
    }
}

impl System<4> for Spherical<'_> {
    fn rhs(&self, t: f64, y: &[f64; 4]) -> [f64; 4] {
        let ([ji, jq, ju, jv], [ai, aq, au, av, rq, ru, rv]) = self.coefficients(t);
        let [i, p, phi, psi] = *y;
        let (sf, cf) = phi.sin_cos();
        let (sp, cp) = psi.sin_cos();
        [
            ji - ai * i - (cf * sp * aq + sf * sp * au + cp * av) * p,
            -ai * p - cf * sp * aq * i - sf * sp * au * i
                + sp * (cf * jq + sf * ju)
                + cp * (-i * av + jv),
            1.0 / p / sp * (cf * (ju - i * au) + sf * (-jq + i * aq))
                - cp / sp * (cf * rq + sf * ru)
                + rv,
            1.0 / p * (sp * (-jv + i * av) + cp * (cf * (jq - aq * i) + sf * (-i * au + ju)))
                + cf * ru
                - sf * rq,
        ]
    }
    fn jacobian(&self, t: f64, y: &[f64; 4]) -> Option<[[f64; 4]; 4]> {
        let ([_ji, jq, ju, jv], [ai, aq, au, av, rq, ru, _rv]) = self.coefficients(t);
        let [i, p, phi, psi] = *y;
        let (sf, cf) = phi.sin_cos();
        let (sp, cp) = psi.sin_cos();
        let cross = -cf * sp * aq - sf * sp * au - cp * av;
        let q = i * aq - jq;
        let u = i * au - ju;
        let v = i * av - jv;
        Some([
            [
                -ai,
                cross,
                -p * (-sf * sp * aq + cf * sp * au),
                -p * (cf * cp * aq + cp * sf * au - sp * av),
            ],
            [
                cross,
                -ai,
                i * sp * (sf * aq - cf * au) + sp * (cf * ju - sf * jq),
                -i * cp * (cf * aq + sf * au) + cp * (cf * jq + sf * ju) + sp * v,
            ],
            [
                1.0 / sp / p * (sf * aq - cf * au),
                1.0 / sp / p.powi(2) * (cf * u - sf * q),
                1.0 / p / sp * (sf * u + cf * q) + 1.0 / sp * (sf * rq - cf * ru),
                cp / sp / sp / p * (cf * u - sf * q) + 1.0 / sp / sp * (cf * rq + sf * ru),
            ],
            [
                (-cf * cp * aq - cp * sf * au + sp * av) / p,
                1.0 / p.powi(2) * (cf * cp * q - sp * v + sf * cp * u),
                1.0 / p * (cp * sf * q - cp * cf * u) - cf * rq - sf * ru,
                1.0 / p * (cf * sp * q + sf * sp * u + cp * v),
            ],
        ])
    }
}

pub(crate) fn integrate_spherical(
    s: &[f64],
    j: &[[f64; 4]],
    k: &[[f64; 7]],
    tau: &[f64],
    atol: f64,
    rtol: f64,
    hmax: f64,
) -> (Vec<[f64; 4]>, usize) {
    let system = Spherical {
        s,
        emission: j,
        opacity: k,
    };
    // The two initial angles are default REAL literals in the original.
    let initial = [1e-8, 1e-8, 0.1_f32 as f64, -0.1_f32 as f64];
    let (mut result, n) = solve_ray(&system, s, j, tau, initial, atol, rtol, hmax);
    for state in &mut result[..n] {
        let [i, p, phi, psi] = *state;
        *state = [
            i,
            p * psi.sin() * phi.cos(),
            p * psi.sin() * phi.sin(),
            p * psi.cos(),
        ];
    }
    (result, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Diagnostic: compare the interpolated coefficients and the integral
    /// against an independent Python RK4 on the same arrays
    /// (/tmp/harm_arrays.f64.bin, written by the harm_pixel example).
    #[test]
    fn diagnostic_harm_arrays() {
        let path = "/tmp/harm_arrays.f64.bin";
        let Ok(bytes) = std::fs::read(path) else {
            return;
        };
        let vals: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
            .collect();
        let n = vals.len() / 12;
        let mut j = vec![[0.0f64; 4]; n];
        let mut a = vec![[0.0f64; 4]; n];
        let mut rho = vec![[0.0f64; 3]; n];
        let mut s = vec![0.0f64; n];
        for i in 0..n {
            for c in 0..4 {
                j[i][c] = vals[i * 12 + c];
            }
            for c in 0..7 {
                let v = vals[i * 12 + 4 + c];
                if c < 4 {
                    a[i][c] = v;
                } else {
                    rho[i][c - 4] = v;
                }
            }
            s[i] = vals[i * 12 + 11];
        }
        let tau: Vec<f64> = crate::calc_opt_depth(&s, &a.iter().map(|x| x[0]).collect::<Vec<_>>())
            .iter()
            .map(|v| -v)
            .collect();
        let (inten, nptsout) = integrate_lsoda(&s, &j, &a, &rho, &tau, 1e-14, 1e-12, 0.001);
        println!(
            "rust converged: I(final)={:e} nptsout={nptsout}",
            inten[nptsout - 1][0]
        );
    }
}

#[cfg(test)]
mod tests_upstream {
    use crate::{opacity_matrix, radtrans_integrate_delo};

    #[test]
    fn diagnostic_upstream_arrays() {
        let path = "/tmp/harm_upstream_arrays.f64.bin";
        let Ok(bytes) = std::fs::read(path) else {
            return;
        };
        let vals: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
            .collect();
        let n = vals.len() / 12;
        let mut j = vec![[0.0f64; 4]; n];
        let mut a = vec![[0.0f64; 4]; n];
        let mut rho = vec![[0.0f64; 3]; n];
        let mut s = vec![0.0f64; n];
        for i in 0..n {
            for c in 0..4 {
                j[i][c] = vals[i * 12 + c];
            }
            for c in 0..7 {
                let v = vals[i * 12 + 4 + c];
                if c < 4 {
                    a[i][c] = v;
                } else {
                    rho[i][c - 4] = v;
                }
            }
            s[i] = vals[i * 12 + 11];
        }
        let tau: Vec<f64> = crate::calc_opt_depth(&s, &a.iter().map(|x| x[0]).collect::<Vec<_>>())
            .iter()
            .map(|v| -v)
            .collect();
        let (inten, nptsout) = super::integrate_lsoda(&s, &j, &a, &rho, &tau, 1e-14, 1e-12, 0.001);
        println!(
            "upstream arrays: my lsoda I(final)={:e}",
            inten[nptsout - 1][0]
        );
        let delo = radtrans_integrate_delo(&s, &tau, &j, &a, &rho, 1e-2);
        println!("upstream arrays: my delo  I(final)={:e}", delo[n - 1][0]);
        let _ = opacity_matrix(&a[0], &rho[0]);
    }
}
