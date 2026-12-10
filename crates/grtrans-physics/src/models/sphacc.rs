//! Bondi/Michel spherical accretion (GR version).
//!
//! Direct translation of `fluid_model_sphacc.f90` (upstream GRTRANS). The
//! stored flow solution (temperature and velocity profiles) is embedded
//! from the upstream source. The profiles use the same single- and double-precision
//! operations as the native routines.

use crate::sphacc_tables::{RVALS, TVALS, UVALS, VVALS};
use grtrans_core::constants::{C2, MP, PI};
use grtrans_core::four_vector::FourVector;
use grtrans_core::interpolate::get_weight_f32;
use std::sync::LazyLock;

// Native grids have default REAL precision. The inverse temperature grid uses
// a double-precision reciprocal before storing the result in default REAL.
static TEMPERATURE_GRID: LazyLock<[f32; RVALS.len()]> =
    LazyLock::new(|| RVALS.map(|r| (1.0 / f64::from(r as f32)) as f32));
static VELOCITY_GRID: LazyLock<[f32; UVALS.len()]> = LazyLock::new(|| UVALS.map(|u| u as f32));

fn profile(u: &[f32], grid: &[f32], values: &[f64]) -> Vec<f32> {
    let mut bracket = 1;
    u.iter()
        .map(|&inverse_radius| {
            let (weight, index) = get_weight_f32(grid, inverse_radius, bracket);
            bracket = index;
            let lower = (index - 1) as usize;
            // Only the first product is promoted by Fortran's (1d0 - weight).
            let first = (1.0 - f64::from(weight)) * f64::from(values[lower] as f32);
            (first + f64::from(weight * values[lower + 1] as f32)) as f32
        })
        .collect()
}

fn temper(u: &[f32]) -> Vec<f32> {
    profile(u, &*TEMPERATURE_GRID, &TVALS)
}

fn vel(u: &[f32]) -> Vec<f32> {
    profile(u, &*VELOCITY_GRID, &VVALS)
}

/// Upstream `sphacc_vals`: returns `(n, B, T, ur)`.
pub fn sphacc_vals(u: &[f32]) -> (Vec<f32>, Vec<f32>, Vec<f32>, Vec<f32>) {
    let gamma = 5.0f32 / 3.0;
    let alpha = 1.0f32 / 4.0;
    let ninf = 1.0f32;
    let tinf = 0.917e-9f32;
    let us = 0.94f32;
    let density_scale =
        f64::from(ninf * alpha / 4.0 / us) * f64::from(2.0 * gamma * tinf).powf(-1.5);
    let n: Vec<f32> = u
        .iter()
        .map(|&ui| (density_scale * (2.0 * f64::from(ui)).powf(1.5)) as f32)
        .collect();
    let t = temper(u);
    let b: Vec<f32> = (0..u.len())
        .map(|i| {
            // B=sqrt(8.*pi*n*mp/2.*c2*u): mixed-kind expression evaluated in
            // f64 and stored in a default real
            ((8.0 * PI * (n[i] as f64) * MP / 2.0 * C2 * (u[i] as f64)).sqrt()) as f32
        })
        .collect();
    let ur = vel(u);
    (n, b, t, ur)
}

/// Upstream `get_sphacc_fluidvars`.
pub fn get_sphacc_fluidvars(x0: &[FourVector], f: &mut crate::fluid::Fluid) {
    let n = x0.len();
    let u32: Vec<f32> = x0.iter().map(|v| (1.0 / v.data[1]) as f32).collect();
    let (nn, b, t, ur) = sphacc_vals(&u32);
    f.rho = nn;
    f.p = t;
    for i in 0..n {
        let ui = u32[i];
        let g00 = -(1.0f32 - 2.0 * ui);
        let grr: f32 = (-1.0f64 / g00 as f64) as f32;
        f.u[i].data[1] = -(ur[i] as f64);
        f.u[i].data[2] = 0.0;
        f.u[i].data[3] = 0.0;
        let ur64 = f.u[i].data[1];
        let grr64 = grr as f64;
        let g0064 = g00 as f64;
        f.u[i].data[0] = ((-grr64 * ur64 * ur64 - 1.0) / g0064).sqrt();
        f.b[i].data[2] = 0.0;
        f.b[i].data[3] = 0.0;
        // The magnetic magnitude and its square are default REAL upstream.
        let b_squared = b[i] * b[i];
        let u0 = f.u[i].data[0];
        f.b[i].data[0] = (ur64 * ur64 * grr64 * f64::from(b_squared)
            / (ur64 * ur64 * g0064 * grr64 + u0 * u0 * g0064 * g0064))
            .sqrt();
        f.b[i].data[1] =
            -(f64::from(b_squared / grr) - f.b[i].data[0] * f.b[i].data[0] * g0064 / grr64).sqrt();
    }
    f.bmag = b;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn velocity_profile_is_smooth() {
        // u values along a nearly radial SPHACC ray (r from ~200 to ~2)
        let u: Vec<f32> = (0..100)
            .map(|i| {
                let r = 200.50125f32 - (i as f32) * (198.49f32 / 99.0);
                1.0 / r
            })
            .collect();
        let ur = vel(&u);
        for (i, v) in ur.iter().enumerate() {
            assert!(
                v.is_finite() && v.abs() < 1.0,
                "vel[{i}] = {v} (u = {})",
                u[i]
            );
        }
        // the stored velocity profile increases monotonically with u
        for i in 1..ur.len() {
            assert!(
                ur[i] >= ur[i - 1] - 1e-6,
                "not monotone at {i}: {} -> {}",
                ur[i - 1],
                ur[i]
            );
        }
    }
}
