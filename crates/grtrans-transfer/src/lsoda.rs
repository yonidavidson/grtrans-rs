//! LSODA transfer dispatch, including the sample convention of radtrans_aux.
use crate::odepack::{self, System};
use std::cell::Cell;

/// Controls passed by the standalone transfer driver to LSODA.
#[derive(Clone, Copy)]
pub struct RayOptions {
    pub atol: f64,
    pub rtol: f64,
    pub hmax: f64,
    pub max_steps: usize,
    pub max_tau: f64,
    /// End index to use when the selected interval has no source.
    pub empty_end: Option<usize>,
}
impl RayOptions {
    fn camera(atol: f64, rtol: f64, hmax: f64) -> Self {
        Self {
            atol,
            rtol,
            hmax,
            max_steps: 100000,
            max_tau: 10.,
            empty_end: None,
        }
    }
}
/// The valid integration interval is first..end. The index for coefficient
/// interpolation is one-based on the reversed mesh, as in radtrans_aux.
pub struct RayHistory<const N: usize> {
    pub intensity: Vec<[f64; N]>,
    pub first: usize,
    pub end: usize,
    pub stats: [usize; 4],
    pub interpolation_index: Option<usize>,
}

struct Transfer<'a, const N: usize> {
    index: &'a Cell<Option<usize>>,
    s: &'a [f64],
    emission: &'a [[f64; N]],
    opacity: &'a [[[f64; N]; N]],
}

fn samples(s: &[f64], lambda: f64) -> (usize, usize, f64) {
    // radtrans_aux hunts the ascending reversed coordinate array, then
    // interpolates values using the next index on the original grid.
    let i = if s[0] >= s[s.len() - 1] {
        s.partition_point(|&v| v > lambda)
    } else {
        s.partition_point(|&v| v <= lambda)
    }
    .clamp(1, s.len() - 1);
    let weight = (lambda - s[i]) / (s[i - 1] - s[i]);
    (i, (i + 1).min(s.len() - 1), weight)
}

impl<const N: usize> System<N> for Transfer<'_, N> {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        let (i, k, w) = samples(self.s, t);
        self.index.set(Some(self.s.len() - i));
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
        self.index.set(Some(self.s.len() - i));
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
    options: RayOptions,
    index: &Cell<Option<usize>>,
) -> RayHistory<N> {
    let n = s.len();
    let mut result = vec![[0.0; N]; n];
    let mut stats = [0; 4];
    if n < 2 && options.empty_end.is_none() {
        if n == 1 {
            result[0] = emission[0];
        }
        return RayHistory {
            intensity: result,
            first: 0,
            end: n,
            stats,
            interpolation_index: None,
        };
    }
    let cutoff = if tau.iter().all(|&v| v <= options.max_tau) {
        n - 1
    } else {
        (grtrans_core::interpolate::locate(tau, options.max_tau) as usize).min(n - 1)
    };
    let first = emission.iter().position(|v| v[0] != 0.0).unwrap_or(0);
    let end = emission[..=cutoff]
        .iter()
        .rposition(|v| v[0] != 0.0)
        .map_or_else(|| options.empty_end.unwrap_or(n).min(n), |i| i + 1);
    if first < end {
        result[first] = initial;
        let last = end - 1;
        if first < last {
            let times: Vec<_> = s[first..=last].iter().rev().copied().collect();
            let mut y = initial;
            let report = odepack::lsoda_basic(
                system,
                &mut y,
                &times,
                &mut result[first..=last],
                options.atol,
                options.rtol,
                odepack::GridControls {
                    stop_at_grid_max: true,
                    max_steps: Some(options.max_steps),
                    max_step: options.hmax,
                    ..Default::default()
                },
            );
            stats = report.stats;
            if report.status < 0 {
                result.fill([0.0; N]);
            }
        }
    }
    RayHistory {
        intensity: result,
        first,
        end,
        stats,
        interpolation_index: index.get(),
    }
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
    let ray = linear_ray(s, s, j, &opacity, tau, RayOptions::camera(atol, rtol, hmax));
    (ray.intensity, ray.end)
}

/// Integrate scalar or linearly polarized intensities with the caller's controls.
pub fn linear_ray<const N: usize>(
    s: &[f64],
    times: &[f64],
    j: &[[f64; N]],
    opacity: &[[[f64; N]; N]],
    tau: &[f64],
    options: RayOptions,
) -> RayHistory<N> {
    let index = Cell::new(None);
    let transfer = Transfer {
        s,
        emission: j,
        opacity,
        index: &index,
    };
    solve_ray(&transfer, times, j, tau, [0.; N], options, &index)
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
    let ray = linear_ray(
        s,
        s,
        &emission,
        &opacity,
        tau,
        RayOptions::camera(atol, rtol, hmax),
    );
    (ray.intensity.into_iter().map(|v| v[0]).collect(), ray.end)
}

// Experimental spherical Stokes equations in radtrans_integrate.f90.
// The solver evolves intensity, polarized amplitude, azimuth and polar angle.
struct Spherical<'a> {
    index: &'a Cell<Option<usize>>,
    s: &'a [f64],
    emission: &'a [[f64; 4]],
    opacity: &'a [[f64; 7]],
}

impl Spherical<'_> {
    fn coefficients(&self, t: f64) -> ([f64; 4], [f64; 7]) {
        let (i, k, w) = samples(self.s, t);
        self.index.set(Some(self.s.len() - i));
        (
            std::array::from_fn(|q| (1.0 - w) * self.emission[i][q] + w * self.emission[k][q]),
            std::array::from_fn(|q| (1.0 - w) * self.opacity[i][q] + w * self.opacity[k][q]),
        )
    }
}

/// Spherical Stokes transfer equation at one point.
pub fn spherical_rhs(
    [ji, jq, ju, jv]: [f64; 4],
    [ai, aq, au, av, rq, ru, rv]: [f64; 7],
    y: &[f64; 4],
) -> [f64; 4] {
    let [i, p, phi, psi] = *y;
    let (sf, cf) = phi.sin_cos();
    let (sp, cp) = psi.sin_cos();
    [
        ji - ai * i - (cf * sp * aq + sf * sp * au + cp * av) * p,
        -ai * p - cf * sp * aq * i - sf * sp * au * i
            + sp * (cf * jq + sf * ju)
            + cp * (-i * av + jv),
        1.0 / p / sp * (cf * (ju - i * au) + sf * (-jq + i * aq)) - cp / sp * (cf * rq + sf * ru)
            + rv,
        1.0 / p * (sp * (-jv + i * av) + cp * (cf * (jq - aq * i) + sf * (-i * au + ju))) + cf * ru
            - sf * rq,
    ]
}

/// Jacobian of the spherical transfer equation.
pub fn spherical_jacobian(
    [_, jq, ju, jv]: [f64; 4],
    [ai, aq, au, av, rq, ru, _]: [f64; 7],
    y: &[f64; 4],
) -> [[f64; 4]; 4] {
    let [i, p, phi, psi] = *y;
    let (sf, cf) = phi.sin_cos();
    let (sp, cp) = psi.sin_cos();
    let cross = -cf * sp * aq - sf * sp * au - cp * av;
    let q = i * aq - jq;
    let u = i * au - ju;
    let v = i * av - jv;
    [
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
    ]
}

/// Earlier expansion retained as radtrans_jac_form_sph_old upstream.
pub fn spherical_jacobian_old(j: [f64; 4], k: [f64; 7], y: &[f64; 4]) -> [[f64; 4]; 4] {
    let mut jac = spherical_jacobian(j, k, y);
    let [i, p, phi, psi] = *y;
    let (sf, cf) = phi.sin_cos();
    let (sp, cp) = psi.sin_cos();
    let [_, aq, au, av, rq, ru, rv] = k;
    let [_, jq, ju, jv] = j;
    let u = i * au - ju + p * cp * rq;
    let q = -i * aq + jq + p * cp * ru;
    jac[2][0] = (sf / sp * aq - cf / sp * au) / p;
    jac[2][1] = (-cf * cp / sp * rq - cp / sp * sf * ru + rv) / p
        - (-cf / sp * u - sf / sp * q + p * rv) / p.powi(2);
    jac[2][2] = (sf / sp * u - cf / sp * q) / p;
    jac[2][3] = (p * cf * rq + cf * cp / sp / sp * u + p * sf * ru + cp / sp / sp * sf * q) / p;
    let u = i * cp * au - cp * ju + p * rq;
    let q = cp * jq + p * ru;
    jac[3][1] = (-sf * rq + cf * ru) / p
        - (-i * cf * cp * aq + sp * (i * av - jv) - sf * u + cf * q) / p.powi(2);
    jac[3][2] = (i * cp * sf * aq - cf * u - sf * q) / p;
    jac[3][3] =
        (i * cf * sp * aq - cf * sp * jq - sf * (-i * sp * au + sp * ju) + cp * (i * av - jv)) / p;
    jac
}

impl System<4> for Spherical<'_> {
    fn rhs(&self, t: f64, y: &[f64; 4]) -> [f64; 4] {
        let (j, k) = self.coefficients(t);
        spherical_rhs(j, k, y)
    }
    fn jacobian(&self, t: f64, y: &[f64; 4]) -> Option<[[f64; 4]; 4]> {
        let (j, k) = self.coefficients(t);
        Some(spherical_jacobian(j, k, y))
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
    let ray = spherical_ray(s, s, j, k, tau, RayOptions::camera(atol, rtol, hmax));
    (ray.intensity, ray.end)
}

/// Integrate spherical Stokes variables, returning Cartesian Stokes intensity.
pub fn spherical_ray(
    s: &[f64],
    times: &[f64],
    j: &[[f64; 4]],
    k: &[[f64; 7]],
    tau: &[f64],
    options: RayOptions,
) -> RayHistory<4> {
    let index = Cell::new(None);
    let system = Spherical {
        index: &index,
        s,
        emission: j,
        opacity: k,
    };
    // The two initial angles are default REAL literals in the original.
    let initial = [1e-8, 1e-8, 0.1_f32 as f64, -0.1_f32 as f64];
    let mut ray = solve_ray(&system, times, j, tau, initial, options, &index);
    for state in &mut ray.intensity[..ray.end] {
        let [i, p, phi, psi] = *state;
        *state = [
            i,
            p * psi.sin() * phi.cos(),
            p * psi.sin() * phi.sin(),
            p * psi.cos(),
        ];
    }
    ray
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
