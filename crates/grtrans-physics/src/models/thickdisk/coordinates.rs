//! Modified Kerr–Schild coordinates of the McKinney THICKDISK model.
use super::super::mckinney_grid::coordinates as shared;
pub use shared::{radial_residual, radius};
use std::f64::consts::{PI, TAU};

/// The upstream THICKDISK coordinate setup hook has an empty body.
pub fn coord_def() {}

/// Modified polar coordinate (upstream calcthmks6_8).
pub fn theta(y: f64, r: f64) -> f64 {
    let slope = f64::from(0.3_f32) + r / 20.;
    let outer = 0.5 * PI * (1. + (slope * (y - 0.5)).atan() / (slope * 0.5).atan());
    let h = 2.
        - f64::from(1.3_f32)
            * (r / f64::from(2.8_f32)).powf(-(0.5 + (r / 15. - 40. / 15.).atan() / PI));
    let inner = PI * y + 0.5 * (1. - h) * (TAU * y).sin();
    let switch = ((r - 40.) / 20.).atan() / PI;
    let blended = inner * (0.5 - switch) + outer * (0.5 + switch);
    let angle = 2. * y - 1.;
    let weight = f64::from(0.15_f32);
    let mid = PI * 0.5 * (weight * angle + (1. - weight) * angle.powi(5) + 1.);
    mid + (0.5 + ((r - 5.) / 2.).atan() / PI) * (blended - mid)
}

/// Original single-precision polar map. Trigonometric expressions involving
/// the double-precision pi constant are widened as in calcthmks6_single.
pub fn theta_f32(y: f32, r: f32) -> f32 {
    let slope = 0.3 + r / 20.;
    let outer =
        (0.5 * PI * f64::from(1. + (slope * (y - 0.5)).atan() / (slope * 0.5).atan())) as f32;
    let power = -(0.5 + f64::from((r / 15. - 40. / 15.).atan()) / PI);
    let h = (2. - f64::from(1.3_f32) * f64::from(r / 2.8).powf(power)) as f32;
    let inner = (PI * f64::from(y) + f64::from((1. - h) * 0.5) * (TAU * f64::from(y)).sin()) as f32;
    let split = f64::from(((r - 40.) / 20.).atan()) / PI;
    let blended = inner * ((0.5 - split) as f32) + outer * ((0.5 + split) as f32);
    let z = 2. * y - 1.;
    let mid = (PI * 0.5 * f64::from(0.15 * z + (1. - 0.15) * z.powi(5) + 1.)) as f32;
    let weight = (0.5 + f64::from(((r - 5.) / 2.).atan()) / PI) as f32;
    mid + weight * (blended - mid)
}

/// Residual of the active MKS6 inverse, which evaluates the angle in single precision.
pub fn polar_residual(x2: f64, r: f64, target: f64) -> f64 {
    target - f64::from(theta_f32(x2 as f32, r as f32))
}

/// Earlier polar residual kept by the original module as findx2mks.
pub fn legacy_polar_residual(x2: f64, r: f64, target: f64) -> f64 {
    target - super::super::mb09::theta(x2, r)
}

/// Invert radius and polar angle on the original radial [0,10] and polar
/// [0,1] grid brackets. Azimuth is supplied in radians and returned in turns.
/// Returns None if either input lies outside the original root bracket.
pub fn grid_coordinates(r: f32, th: f32, ph: f32, radial_break: f64) -> Option<[f32; 3]> {
    shared::invert(r, th, ph, radial_break, polar_residual)
}

/// Contravariant grid-basis four-vector components to Kerr–Schild components.
pub fn grid_vector_to_ks(v: [f64; 4], x1: f64, x2: f64, radial_break: f64) -> [f64; 4] {
    shared::vector_to_ks(v, x1, x2, radial_break, theta)
}
