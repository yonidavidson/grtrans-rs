//! Scalar synchrotron emission and absorption from a binned electron spectrum.
//! Implements `emis_model_bins` and `synchbinemis` from GRTRANS.
use grtrans_core::constants::{C, E, M, PI};

/// Lorentz-factor midpoints and widths of logarithmically spaced bins.
#[derive(Clone, Debug)]
pub struct GammaBins {
    bins: Vec<(f64, f64)>,
}

impl GammaBins {
    pub fn new(min: f64, max: f64, count: usize) -> Result<Self, String> {
        if !(min > 0.0 && max > min && max.is_finite()) || count == 0 {
            return Err("electron bins require positive, finite, increasing gamma bounds and a nonzero count".into());
        }
        let spacing = (max.ln() - min.ln()) / count as f64;
        let ratio = spacing.exp();
        let mut center = (min.ln() + 0.5 * spacing).exp();
        let mut edge = min;
        let mut bins = Vec::with_capacity(count);
        for i in 0..count {
            let next = if i + 1 == count { max } else { edge * ratio };
            bins.push((center, next - edge));
            center *= ratio;
            edge = next;
        }
        Ok(Self { bins })
    }

    /// Use explicitly supplied bin centers and widths, as in standalone synchbinemis.
    pub fn from_centers_and_widths(centers: &[f64], widths: &[f64]) -> Result<Self, String> {
        if centers.len() != widths.len() {
            return Err("bin centers and widths have different lengths".into());
        }
        Ok(Self {
            bins: centers
                .iter()
                .copied()
                .zip(widths.iter().copied())
                .collect(),
        })
    }
    /// Each pair contains the Lorentz-factor center and width in native bin order.
    pub fn centers_and_widths(&self) -> &[(f64, f64)] {
        &self.bins
    }

    pub(crate) fn len(&self) -> usize {
        self.bins.len()
    }

    /// Return (j_I, alpha_I) for one fluid sample. The electron number density
    /// is differential in gamma, in the same order as the logarithmic bins.
    pub fn coefficients(&self, nu: f64, field: f64, pitch: f64, density: &[f64]) -> (f64, f64) {
        assert_eq!(self.bins.len(), density.len());
        let perpendicular = field * pitch.sin();
        if perpendicular == 0.0 {
            return (0.0, 0.0);
        }
        let frequency = 3.0 * E * perpendicular / (4.0 * PI * M * C);
        let mut emission = 0.0;
        let mut absorption = 0.0;
        for (&(gamma, width), &number) in self.bins.iter().zip(density) {
            let x = nu / (frequency * gamma.powi(2));
            if x >= 1000.0 {
                continue;
            }
            let (fx, k53) = synchrotron_kernels(x);
            emission += fx * number * width;
            absorption += k53 * number * width / gamma.powi(5);
        }
        let sqrt3 = f64::from(3.0_f32.sqrt());
        let b_sin = field.abs() * pitch.sin();
        (
            emission * sqrt3 * E.powi(3) * b_sin / (4.0 * PI.powi(2) * M * C.powi(2)),
            absorption * 4.0 * PI * E / (f64::from(3.0_f32 * 3.0_f32.sqrt()) * b_sin),
        )
    }
}

/// Single-electron emission F(x) and absorption K₅/₃(x) fits used in synchbinemis.
pub fn synchrotron_kernels(x: f64) -> (f64, f64) {
    if x >= 1000. {
        return (0., 0.);
    }
    // The fit parameters and exponents are default REAL literals upstream.
    let root = x.sqrt();
    let third = x.powf((1.0_f32 / 3.0) as f64);
    let prefactor = f64::from(1.2533141373155_f32);
    let decay = (-x).exp();
    let f1 = (-0.97947838884478688_f32 as f64 * x - 0.83333239129525072_f32 as f64 * root
        + 0.15541796026816246_f32 as f64 * third)
        .exp();
    let f2 = 1.0
        - (-0.0469247165562628882_f32 as f64 * x - 0.7005501805646288_f32 as f64 * root
            + 0.0103876297841949544_f32 as f64 * third)
            .exp();
    let fx = 2.149528241534479_f32 as f64 * third * f1 + prefactor * root * decay * f2;
    let k53 = if x <= 1e-6_f32 as f64 {
        6.7e16_f32 as f64
    } else {
        let k1 = (-1.0194198041210243_f32 as f64 * x + 0.28011396300530672_f32 as f64 * root
            - 0.0771058491739234908_f32 as f64 * third)
            .exp();
        let k2 = 1.0 - (-15.761577796582387_f32 as f64 * x).exp();
        1.433018827689652_f32 as f64 * x.powf((-5.0_f32 / 3.0) as f64) * k1
            + prefactor * root.recip() * decay * k2
    };
    (fx, k53)
}
