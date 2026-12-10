//! Hot spot model of Schnittman & Bertschinger (2004),
//! `fluid_model_hotspot_schnittman.f90` plus
//! `get_schnittman_hotspot_fluidvars` / `convert_fluidvars_schnittman_hotspot`
//! from `fluid.f90`. Cartesian Gaussian spot with a local Keplerian velocity
//! and a toroidal field (the f32 metric path, as upstream).

use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, calc_rms};

use crate::fluid::Fluid;

/// Upstream module state (`rspot, r0spot, n0spot, tspot`).
#[derive(Clone, Copy, Debug)]
pub struct SchnittmanState {
    pub rspot: f64,
    pub r0spot: f64,
    pub n0spot: f64,
    pub tspot: f64,
}

impl Default for SchnittmanState {
    fn default() -> Self {
        SchnittmanState {
            rspot: 1.5,
            r0spot: 6.0,
            n0spot: 1e4,
            tspot: 0.0,
        }
    }
}

/// Upstream `init_schnittman_hotspot`.
pub fn init_schnittman_hotspot(state: &mut SchnittmanState, rs: f64, r0: f64, n0: f64) {
    state.rspot = f64::from(rs as f32);
    state.r0spot = f64::from(r0 as f32);
    state.n0spot = f64::from(n0 as f32);
    state.tspot = 0.0;
}

impl SchnittmanState {
    /// Advance the original single-precision orbital clock.
    pub fn advance(&mut self, dt: f32) {
        self.tspot = f64::from(self.tspot as f32 + dt);
    }
}

/// Upstream `schnittman_hotspot_vals`: Cartesian Gaussian spot density.
pub fn schnittman_hotspot_vals(state: &SchnittmanState, x0: &[FourVector], a: f64) -> Vec<f64> {
    let radius = state.r0spot as f32;
    let width = state.rspot as f32;
    let omega = (1.0 / (f64::from(radius).powf(1.5) + f64::from(a as f32))) as f32;
    let dcrit = 16. * width.powi(2);
    x0.iter()
        .map(|x| {
            let [t, r, th, phi] = x.data.map(|v| v as f32);
            let (sx, sy, sz) = (
                r * th.sin() * phi.cos(),
                r * th.sin() * phi.sin(),
                r * th.cos(),
            );
            let phispot = omega * (t + state.tspot as f32);
            let (xspot, yspot) = (radius * phispot.cos(), radius * phispot.sin());
            let d2 = (sx - xspot).powi(2) + (sy - yspot).powi(2) + sz * sz;
            if d2 < dcrit {
                // upstream returns a unit Gaussian (n0spot is not used)
                f64::from((-d2 / 2.0 / width / width).exp())
            } else {
                0.0
            }
        })
        .collect()
}

/// Upstream `get_schnittman_hotspot_fluidvars`: local Keplerian velocity with
/// the ISCO-branch merge, and a toroidal field (f32 metric).
pub fn get_schnittman_hotspot_fluidvars(
    state: &SchnittmanState,
    x0: &[FourVector],
    a: f64,
    f: &mut Fluid,
) {
    let n = schnittman_hotspot_vals(state, x0, a);
    let spin = a as f32;
    let a = f64::from(spin);
    let rms = calc_rms(a) as f32;
    let a2 = spin * spin;
    let lc = (f64::from(rms * rms - 2. * spin * rms.sqrt() + a2)
        / (f64::from(rms).powf(1.5) - 2. * f64::from(rms.sqrt()) + a)) as f32;
    for (i, x) in x0.iter().enumerate() {
        let (r, th) = (x.data[1], x.data[2]);
        f.rho[i] = n[i] as f32;
        let orbital = 1. / (r.powf(1.5) + a);
        let omega = orbital as f32;
        let metric = blmetric_cov_f32(r as f32, th as f32, spin);
        let gtt = metric.0[0] as f32;
        let gtp = metric.0[3] as f32;
        let gpp = metric.0[9] as f32;
        let circular = f64::from(gtt)
            + 2. * f64::from(gtp) * f64::from(omega)
            + f64::from(gpp * omega * omega);
        let (u0, u3) = if (circular as f32) < 0. {
            let ut = (-1. / circular).sqrt();
            (ut, f64::from(omega) * ut)
        } else {
            let d = (r * r - 2. * r + f64::from(a2)) as f32;
            let hc = ((2. * r - f64::from(spin * lc)) / f64::from(d)) as f32;
            let ar =
                ((r * r + f64::from(a2)).powi(2) - f64::from(a2 * d) * th.sin().powi(2)) as f32;
            let om = (2. * a * r / f64::from(ar)) as f32;
            let fallback = if r > f64::from(rms) {
                orbital
            } else {
                f64::from(lc + spin * hc) / (r * r + 2. * r * (1. + f64::from(hc)))
            };
            let omt = fallback.max(f64::from(om)) as f32;
            let ut = f64::from((-1. / (gtt + 2. * gtp * omt + gpp * omt * omt)).sqrt());
            (ut, f64::from(omt) * ut)
        };
        let determinant = f64::from(gpp * gtt - gtp * gtp);
        let gtp = f64::from(gtp);
        let gfac = f64::from(
            (1. / (determinant
                * (f64::from(gpp) * u3 * u3 + u0 * (2. * gtp * u3 + f64::from(gtt) * u0)))
                .sqrt()) as f32,
        );
        let azimuthal = f64::from(gpp) * u3 + gtp * u0;
        let b0 = gfac * azimuthal.abs();
        let b3 = -azimuthal.signum() * (u0 * f64::from(gtt) + gtp * u3) * gfac;
        f.u[i] = FourVector::flat([u0, 0.0, 0.0, u3]);
        f.u[i].assign_metric(metric);
        f.b[i] = FourVector::flat([b0, 0.0, 0.0, b3]);
        f.b[i].assign_metric(metric);
        f.bmag[i] = f.b[i].dot(&f.b[i]).sqrt() as f32;
    }
}

/// Upstream `convert_fluidvars_schnittman_hotspot`: ncgs=rho, bcgs=1.0.
/// Upstream leaves ncgsnth/tcgs unassigned; we set ncgsnth=rho and tcgs=0 so
/// the non-thermal emissivities are well-defined (documented choice).
pub fn convert_schnittman(f: &Fluid) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let ncgs: Vec<f64> = f.rho.iter().map(|v| *v as f64).collect();
    let ncgsnth = ncgs.clone();
    let bcgs = vec![1.0; ncgs.len()];
    let tcgs = vec![0.0; ncgs.len()];
    (ncgs, ncgsnth, bcgs, tcgs)
}
