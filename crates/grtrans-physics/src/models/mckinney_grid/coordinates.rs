//! Radial stretching, root brackets and vector derivatives shared by the two McKinney models.
use std::f64::consts::{PI, TAU};

pub(super) fn log_radius(x1: f64, radial_break: f64) -> f64 {
    x1 + (x1 - radial_break).max(0.).powi(10)
}

/// Radius at the logarithmic grid coordinate, with the outer tenth-power stretch.
pub fn radius(x1: f64, radial_break: f64) -> f64 {
    log_radius(x1, radial_break).exp()
}

/// Residual of the radial inverse.
pub fn radial_residual(x1: f64, r: f64, radial_break: f64) -> f64 {
    r - radius(x1, radial_break)
}

pub(in crate::models) fn invert(
    r: f32,
    th: f32,
    ph: f32,
    radial_break: f64,
    polar_residual: fn(f64, f64, f64) -> f64,
) -> Option<[f32; 3]> {
    use grtrans_core::math::zbrent;
    let r = f64::from(r);
    // The Fortran caller passes the breakpoint through its default-REAL args.
    let radial = |x| radial_residual(x, r, f64::from(radial_break as f32));
    let polar = |y| polar_residual(y, r, f64::from(th));
    if !(radial(0.) >= 0. && radial(10.) <= 0. && polar(0.) >= 0. && polar(1.) <= 0.) {
        return None;
    }
    Some([
        zbrent(radial, 0., 10., 1e-6) as f32,
        zbrent(polar, 0., 1., 1e-6) as f32,
        (f64::from(ph / 2.) / PI) as f32,
    ])
}

pub(in crate::models) fn vector_to_ks(
    v: [f64; 4],
    x: f64,
    y: f64,
    radial_break: f64,
    theta: fn(f64, f64) -> f64,
) -> [f64; 4] {
    let [dr, tx, ty] = jacobian(x, y, radial_break, theta);
    [v[0], dr * v[1], ty * v[2] + tx * v[1], TAU * v[3]]
}

pub(in crate::models) fn jacobian(
    x: f64,
    y: f64,
    radial_break: f64,
    theta: fn(f64, f64) -> f64,
) -> [f64; 3] {
    let r = radius(x, radial_break);
    let dx = if x == 0. { 1e-4 } else { 1e-4 * x };
    let dr = 1e-4 * r;
    let dy = if y == 0. { 1e-6 } else { 1e-6 * y };
    let drdx = (radius(x + 0.5 * dx, radial_break) - radius(x - 0.5 * dx, radial_break)) / dx;
    [
        drdx,
        drdx * (theta(y, r + 0.5 * dr) - theta(y, r - 0.5 * dr)) / dr,
        (theta(y + 0.5 * dy, r) - theta(y - 0.5 * dy, r)) / dy,
    ]
}
