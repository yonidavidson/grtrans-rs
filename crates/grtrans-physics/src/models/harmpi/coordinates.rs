//! Standard HARMPI modified Kerr–Schild coordinates (the non-BL3 grid).
use grtrans_core::{four_vector::FourVector, math::zbrent};
use std::f64::consts::{FRAC_PI_2, PI};

/// Target polar angle minus the physical angle at the computational x2.
/// The native array overload takes the slope from its first argument row.
pub fn polar_residual(x2: f64, theta: f64, slope: f64) -> f64 {
    let shifted = 1. + x2;
    theta - (FRAC_PI_2 * shifted + 0.5 * (1. - slope) * (PI * shifted).sin())
}

/// Convert a positive radius, polar angle and azimuth to simulation coordinates.
/// The poles map to −1 and +1. As in transformbl2mksh, the root solve uses
/// the single-precision value of the header slope.
pub fn grid_coordinates(r: f32, theta: f32, phi: f32, slope: f64) -> [f32; 3] {
    let x2 = if theta >= std::f32::consts::PI {
        1.
    } else if theta <= 0. {
        -1.
    } else {
        zbrent(
            |x| polar_residual(x, f64::from(theta), f64::from(slope as f32)),
            -1.,
            1.,
            1e-6,
        ) as f32
    };
    [r.ln(), x2, phi]
}

pub(super) fn polar_derivative(x2: f32, slope: f64) -> f64 {
    let angle = PI * f64::from(1. + x2);
    f64::from((FRAC_PI_2 * (1. + (1. - slope) * angle.cos())) as f32)
}

/// Convert contravariant components to spherical Kerr–Schild components.
/// The radial multiplier is the original routine's r argument. HARMPI's
/// dump reader passes its stored x1 field here.
pub fn grid_vector_to_ks(mut vector: FourVector, r: f32, x2: f32, slope: f64) -> FourVector {
    vector.data[1] *= f64::from(r);
    vector.data[2] *= polar_derivative(x2, slope);
    vector
}
