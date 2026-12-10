//! Modified Kerr–Schild coordinates in the MB09 GRTRANS module.
use super::super::mckinney_grid::coordinates as shared;
pub use super::super::thickdisk::coordinates::{theta as theta_mks6, theta_f32 as theta_mks6_f32};
pub use shared::{radial_residual, radius};
use std::f64::consts::{PI, TAU};

/// Double-precision defcoord=9 polar angle.
pub fn theta(x: f64, r: f64) -> f64 {
    let g = -f64::from(0.3_f32) * (0.5 + ((r - 80.) / 20.).atan() / PI);
    let h = 2. - f64::from(1.3_f32) * (r / f64::from(2.8_f32)).powf(g);
    if x < 0.5 {
        PI * x + (1. - h) * 0.5 * (TAU * x).sin()
    } else {
        PI * x - (1. - h) * 0.5 * (TAU * (1. - x)).sin()
    }
}

/// Single-precision defcoord=9 polar angle.
pub fn theta_f32(x: f32, r: f32) -> f32 {
    let g = (-f64::from(0.3_f32) * (0.5 + f64::from(((r - 80.) / 20.).atan()) / PI)) as f32;
    let h = 2. - 1.3 * (r / 2.8).powf(g);
    let k = f64::from((1. - h) / 2.);
    let base = PI * f64::from(x);
    (if x < 0.5 {
        base + k * (TAU * f64::from(x)).sin()
    } else {
        base - k * (TAU * f64::from(1. - x)).sin()
    }) as f32
}

/// Residual used by the MB09 camera's polar inverse.
pub fn polar_residual(x: f64, r: f64, angle: f64) -> f64 {
    angle - theta(x, r)
}

/// The upstream findx2mks6 calls the MB09 single-precision defcoord=9 map.
pub fn polar_residual_f32(x: f64, r: f64, angle: f64) -> f64 {
    angle - f64::from(theta_f32(x as f32, r as f32))
}

/// Invert the original radial [0,10] and polar [0,1] brackets and return
/// azimuth in turns. Returns None when an input lies outside the brackets.
pub fn grid_coordinates(r: f32, th: f32, ph: f32, radial_break: f64) -> Option<[f32; 3]> {
    shared::invert(r, th, ph, radial_break, polar_residual)
}

/// Transform grid-basis contravariant components to Kerr–Schild components.
pub fn grid_vector_to_ks(v: [f64; 4], x: f64, y: f64, radial_break: f64) -> [f64; 4] {
    shared::vector_to_ks(v, x, y, radial_break, theta)
}
