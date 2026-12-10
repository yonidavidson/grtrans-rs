//! Per-cell electron prescriptions from upstream `fluid.f90`. Array-based
//! model conversions use these same functions at each sampled point.
use grtrans_core::constants::{C2, K, M, MP, PI};

fn temperature_ratio(beta: f64, field: f32, low: f64, high: f64) -> f64 {
    if field > 0. {
        let b2 = beta * beta;
        high * b2 / (1. + b2) + low / (1. + b2)
    } else {
        high
    }
}

/// Proton-to-electron temperature ratio given gas pressure and magnetic
/// field in simulation units. The original `rho` and `beta_trans` are unused.
pub fn monika_e(pressure: f32, field: f32, low: f64, high: f64) -> f64 {
    let beta = f64::from(pressure / (field * field)) / 0.5;
    temperature_ratio(beta, field, low, high)
}

/// CGS version of the temperature-ratio prescription. Supply mass density,
/// the input temperature and the Heaviside–Lorentz field. The square of the
/// stored field is evaluated in single precision, as in the native routine.
pub fn monika_e_orig(rho: f32, temperature: f32, field: f32, low: f64, high: f64) -> f64 {
    let beta = 2. * f64::from(rho) * K * f64::from(temperature) / MP / f64::from(field * field);
    temperature_ratio(beta, field, low, high)
}

/// EHT electron temperature in kelvin. The two temperature inputs are
/// Tp + Te and Tp + 2 Te, respectively.
pub fn charles_e(rho: f32, tp_te: f32, tp_2te: f32, field: f32, low: f64, high: f64) -> f64 {
    f64::from(tp_2te) / (2. + monika_e_orig(rho, tp_te, field, low, high))
}

/// Electron temperature in kelvin from the stored electron entropy.
pub fn ressler_e(rho: f32, entropy: f32) -> f64 {
    let theta = MP / M * f64::from(entropy) * f64::from(rho).powf(4. / 3. - 1.);
    theta * M * C2 / K
}

/// Electron heating fraction from the ion magnetization.
pub fn werner_e(rho: f32, field: f32) -> f64 {
    let sigma = f64::from(field).powi(2) / f64::from(rho) / 5.;
    0.25 + 0.25 * (sigma / (2. + sigma)).sqrt()
}

/// Number density of nonthermal electrons in cells with B²/rho above one.
/// The upstream expression depends on p1 alone.
pub fn nonthermale_b2(alpha: f64, gmin: f64, p1: f64, b2_rho: f64, field_cgs: f64) -> f64 {
    if b2_rho > 1. {
        alpha * field_cgs.powi(2) / 8. / PI / gmin * (p1 - 2.) / (p1 - 1.) / 8.2e-7
    } else {
        0.
    }
}

/// Apply the upstream magnetization cutoff to a cell in CGS units.
/// Returns its pre-cut magnetization for the KORAL disk and jet selections.
pub fn andrew_sigcut(
    field: f64,
    mass_density: &mut f64,
    temperature: &mut f64,
    number_density: &mut f64,
    cutoff: f64,
) -> f64 {
    let sigma = field * field / (*mass_density * 8.988e20 * 4.0 * PI);
    if sigma >= cutoff {
        *mass_density = 0.0;
        *number_density = 0.0;
        *temperature = 1e9;
    }
    sigma
}
