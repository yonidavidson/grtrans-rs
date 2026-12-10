//! Polarized synchrotron emissivities.
//!
//! Translation target: `polsynchemis.f90` (upstream GRTRANS).
//! Currently ported: the Planck function (`bnu`), the power-law
//! coefficients (`polsynchpl`, `synchpl`) and their interpolation tables
//! (extracted verbatim into [`crate::polsynch_tables`]).

use crate::polsynch_tables::TABLES;
use grtrans_core::constants::{C, C2, E as EC, H, K, M as ME, PI};
use std::sync::OnceLock;

/// Planck spectrum for an array of temperatures (cgs), upstream `bnu`
/// (`polsynchemis.f90` lines 1014-1032).
///
/// Uses the Rayleigh-Jeans limit for `h nu / k T < 1e-6` and replaces exact
/// zeros by machine epsilon, as upstream.
pub fn bnu(t: &[f64], nu: f64) -> Vec<f64> {
    t.iter().map(|&temp| planck_at(temp, nu)).collect()
}

/// Planck spectrum at one temperature and frequency (CGS).
pub fn planck_at(temp: f64, nu: f64) -> f64 {
    let value = if H * nu / K / temp < 1e-6 {
        2.0 * nu * nu * K * temp / C2
    } else {
        2.0 * H * nu / C2 * nu * nu / ((H * nu / K / temp).exp() - 1.0)
    };
    if value == 0. {
        f64::EPSILON
    } else {
        value
    }
}

/// The log-transformed interpolation tables (upstream applies `log` at
/// initialization).
pub struct Tables {
    pub gxvals: [f64; 181],
    pub gyvals: [f64; 543],
    pub xvals: [f64; 81],
    pub yavals: [f64; 243],
    pub ypvals: [f64; 243],
    pub yvvals: [f64; 243],
    pub yapvals: [f64; 243],
    pub yavvals: [f64; 243],
}

/// Borrowed log-space tables, including tables supplied by standalone callers.
pub struct PowerLawTables<'a> {
    pub gxvals: &'a [f64],
    pub gyvals: &'a [f64],
    pub xvals: &'a [f64],
    pub yavals: &'a [f64],
    pub ypvals: &'a [f64],
    pub yvvals: &'a [f64],
    pub yapvals: &'a [f64],
    pub yavvals: &'a [f64],
}

impl Tables {
    pub fn view(&self) -> PowerLawTables<'_> {
        PowerLawTables {
            gxvals: &self.gxvals,
            gyvals: &self.gyvals,
            xvals: &self.xvals,
            yavals: &self.yavals,
            ypvals: &self.ypvals,
            yvvals: &self.yvvals,
            yapvals: &self.yapvals,
            yavvals: &self.yavvals,
        }
    }
}

pub fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = Tables {
            gxvals: [0.0; 181],
            gyvals: [0.0; 543],
            xvals: [0.0; 81],
            yavals: [0.0; 243],
            ypvals: [0.0; 243],
            yvvals: [0.0; 243],
            yapvals: [0.0; 243],
            yavvals: [0.0; 243],
        };
        for (dst, src) in t.gxvals.iter_mut().zip(TABLES.gxvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.gyvals.iter_mut().zip(TABLES.gyvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.xvals.iter_mut().zip(TABLES.xvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.yavals.iter_mut().zip(TABLES.yavals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.ypvals.iter_mut().zip(TABLES.ypvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.yvvals.iter_mut().zip(TABLES.yvvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.yapvals.iter_mut().zip(TABLES.yapvals.iter()) {
            *dst = src.ln();
        }
        for (dst, src) in t.yavvals.iter_mut().zip(TABLES.yavvals.iter()) {
            *dst = src.ln();
        }
        t
    })
}

/// Upstream `find_inds_gxp`: table indices for one point.
pub fn find_inds_gxp(x: f64, p: f64, xv: &[f64]) -> (usize, usize) {
    let nx = xv.len();
    let xx = x.ln();
    let mut ix = ((xx - xv[0]) / (xv[nx - 1] - xv[0]) * nx as f64) as i64;
    // merge(merge(ix,1,ix.gt.1),nx-1,ix.lt.(nx-1))
    if ix <= 1 {
        ix = 1;
    }
    if ix >= (nx as i64 - 1) {
        ix = nx as i64 - 1;
    }
    let ix = ix as usize; // 1-based
                          // iy: p<=3.2 -> 0; 3.2<p<5 -> 1; p>=5 -> 2
    let iy = if p <= 3.2 {
        0
    } else if p < 5.0 {
        1
    } else {
        2
    };
    (ix, iy)
}

/// Upstream `interp_gxp`: interpolate in log space and exponentiate.
pub fn interp_gxp(x: f64, ix: usize, iy: usize, xv: &[f64], yv: &[f64]) -> f64 {
    let xx = x.ln();
    let indx = iy * xv.len() + (ix - 1); // 0-based
    let yix = yv[indx];
    let yix1 = yv[indx + 1];
    let xix = xv[ix - 1];
    let xix1 = xv[ix];
    let slope = (yix1 - yix) / (xix1 - xix);
    (yix + slope * (xx - xix)).exp()
}

/// The six G-functions of `get_polsynchpl_facs`.
pub fn get_polsynchpl_facs(
    xmin: &[f64],
    xmax: &[f64],
    p: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    get_polsynchpl_facs_with_tables(&tables().view(), xmin, xmax, p)
}

pub fn get_polsynchpl_facs_with_tables(
    t: &PowerLawTables,
    xmin: &[f64],
    xmax: &[f64],
    p: &[f64],
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = xmin.len();
    let mut gfac = vec![0.0; n];
    let mut gpfac = vec![0.0; n];
    let mut gvfac = vec![0.0; n];
    let mut gafac = vec![0.0; n];
    let mut gapfac = vec![0.0; n];
    let mut gavfac = vec![0.0; n];
    for i in 0..n {
        let (ix2, iy2) = find_inds_gxp(xmax[i], p[i], t.gxvals);
        let (ix1, iy1) = find_inds_gxp(xmin[i], p[i], t.gxvals);
        gfac[i] = interp_gxp(xmax[i], ix2, iy2, t.gxvals, t.gyvals)
            - interp_gxp(xmin[i], ix1, iy1, t.gxvals, t.gyvals);
        let (ix2, iy2) = find_inds_gxp(xmax[i], p[i], t.xvals);
        let (ix1, iy1) = find_inds_gxp(xmin[i], p[i], t.xvals);
        gafac[i] = interp_gxp(xmax[i], ix2, iy2, t.xvals, t.yavals)
            - interp_gxp(xmin[i], ix1, iy1, t.xvals, t.yavals);
        gpfac[i] = interp_gxp(xmax[i], ix2, iy2, t.xvals, t.ypvals)
            - interp_gxp(xmin[i], ix1, iy1, t.xvals, t.ypvals);
        gapfac[i] = interp_gxp(xmax[i], ix2, iy2, t.xvals, t.yapvals)
            - interp_gxp(xmin[i], ix1, iy1, t.xvals, t.yapvals);
        gvfac[i] = interp_gxp(xmax[i], ix2, iy2, t.xvals, t.yvvals)
            - interp_gxp(xmin[i], ix1, iy1, t.xvals, t.yvvals);
        gavfac[i] = interp_gxp(xmax[i], ix2, iy2, t.xvals, t.yavvals)
            - interp_gxp(xmin[i], ix1, iy1, t.xvals, t.yavvals);
    }
    (gfac, gpfac, gvfac, gafac, gapfac, gavfac)
}

/// Intensity emission and absorption factors for the unpolarized power-law fit.
pub fn get_synchpl_facs(t: &PowerLawTables, xmin: f64, xmax: f64, p: f64) -> (f64, f64) {
    let (ix2, iy2) = find_inds_gxp(xmax, p, t.gxvals);
    let (ix1, iy1) = find_inds_gxp(xmin, p, t.gxvals);
    let gfac = interp_gxp(xmax, ix2, iy2, t.gxvals, t.gyvals)
        - interp_gxp(xmin, ix1, iy1, t.gxvals, t.gyvals);
    let (ix1, iy1) = find_inds_gxp(xmin, p, t.xvals);
    let (ix2, iy2) = find_inds_gxp(xmax, p, t.xvals);
    let gafac = interp_gxp(xmax, ix2, iy2, t.xvals, t.yavals)
        - interp_gxp(xmin, ix1, iy1, t.xvals, t.yavals);
    (gfac, gafac)
}

/// Upstream `polsynchpl`: polarized power-law synchrotron coefficients
/// (11 outputs per point).
#[allow(clippy::too_many_arguments)]
pub fn polsynchpl(
    nu: &[f64],
    nnth: &[f64],
    b: &[f64],
    th: &[f64],
    p: &[f64],
    gmin: &[f64],
    gmax: f64,
) -> Vec<[f64; 11]> {
    polsynchpl_with_tables(&tables().view(), nu, nnth, b, th, p, gmin, gmax)
}

#[allow(clippy::too_many_arguments)]
pub fn polsynchpl_with_tables(
    t: &PowerLawTables,
    nu: &[f64],
    nnth: &[f64],
    b: &[f64],
    th: &[f64],
    p: &[f64],
    gmin: &[f64],
    gmax: f64,
) -> Vec<[f64; 11]> {
    let n = nu.len();
    let mut out = vec![[0.0f64; 11]; n];
    let nufloor = 1e-10;
    let thsafe = 1e-10;
    let mut xmin = vec![0.0; n];
    let mut xmax = vec![0.0; n];
    let mut tanth = vec![0.0; n];
    let mut sinth = vec![0.0; n];
    let mut nubperp = vec![0.0; n];
    let mut a_pref = vec![0.0; n];
    for i in 0..n {
        tanth[i] = th[i].tan() + if th[i].cos() >= 0.0 { 1.0 } else { -1.0 } * thsafe;
        sinth[i] = th[i].sin() + thsafe;
        nubperp[i] = EC * b[i] / ME / C / 2.0 / PI * sinth[i] + nufloor;
        let nucmin = 1.5 * nubperp[i] * gmin[i].powi(2);
        let nucmax = 1.5 * nubperp[i] * gmax * gmax;
        xmin[i] = nu[i] / nucmin;
        xmax[i] = nu[i] / nucmax;
        a_pref[i] = (p[i] - 1.0) * nnth[i] / (gmin[i].powf(1.0 - p[i]) - gmax.powf(1.0 - p[i]));
    }
    let (gxfac, gpfac, gvfac, gafac, gapfac, gavfac) =
        get_polsynchpl_facs_with_tables(t, &xmin, &xmax, p);
    for i in 0..n {
        let omega0 = nubperp[i] * 2.0 * PI;
        let omega = nu[i] * 2.0 * PI;
        let a = a_pref[i];
        let jfac = a * EC * EC / C * 3.0f64.sqrt() / 4.0
            * (3.0 * nubperp[i] / 2.0 / nu[i]).powf((p[i] - 1.0) / 2.0)
            * nubperp[i];
        let ji = jfac * gxfac[i];
        let jq = jfac * gpfac[i];
        let jv = jfac * 4.0 / 3.0 / tanth[i] * (3.0 * nubperp[i] / 2.0 / nu[i]).sqrt() * gvfac[i];
        let alpha = (p[i] - 1.0) / 2.0;
        let kperp = a * EC * EC / ME / C / nubperp[i];
        let nui = gmin[i] * gmin[i] * nubperp[i];
        let kstaralphaq = 1.0;
        let kstaralphav = 2.0 * (alpha + 3.0 / 2.0) / (alpha + 1.0);
        let kstarq = kstaralphaq
            * kperp
            * (nubperp[i] / nu[i]).powi(3)
            * gmin[i].powf(-2.0 * alpha + 1.0)
            * (1.0 - (nui / nu[i]).powf(alpha - 1.0 / 2.0))
            * (alpha - 1.0 / 2.0).powi(-1);
        let kstarv = kstaralphav
            * kperp
            * (nubperp[i] / nu[i]).powi(2)
            * gmin[i].ln()
            * gmin[i].powf(-2.0 * (alpha + 1.0))
            / tanth[i];
        let afac = (2.0 * PI).powi(3) * a * EC * EC * 3.0f64.sqrt() * omega0 * (p[i] + 2.0)
            / 32.0
            / PI.powi(2)
            / ME
            / C
            / omega.powi(2)
            * (2.0 * omega / 3.0 / omega0).powf(-p[i] / 2.0);
        let ai = afac * gafac[i];
        let aq = afac * gapfac[i];
        let av =
            afac * 4.0 / 3.0 / tanth[i] * gavfac[i] * (2.0 * omega / 3.0 / omega0).powf(-1.0 / 2.0);
        out[i][0] = ji;
        out[i][1] = jq;
        out[i][2] = 0.0;
        out[i][3] = jv;
        out[i][4] = ai;
        out[i][5] = aq;
        out[i][6] = 0.0;
        out[i][7] = av;
        out[i][8] = kstarq;
        out[i][9] = 0.0;
        out[i][10] = kstarv;
    }
    out
}

/// Upstream `synchpl`: unpolarized power-law synchrotron coefficients.
#[allow(clippy::too_many_arguments)]
pub fn synchpl(
    nu: &[f64],
    nnth: &[f64],
    b: &[f64],
    th: &[f64],
    p: &[f64],
    gmin: &[f64],
    gmax: f64,
) -> Vec<[f64; 11]> {
    synchpl_with_tables(&tables().view(), nu, nnth, b, th, p, gmin, gmax)
}

#[allow(clippy::too_many_arguments)]
pub fn synchpl_with_tables(
    t: &PowerLawTables,
    nu: &[f64],
    nnth: &[f64],
    b: &[f64],
    th: &[f64],
    p: &[f64],
    gmin: &[f64],
    gmax: f64,
) -> Vec<[f64; 11]> {
    let n = nu.len();
    let mut out = vec![[0.0f64; 11]; n];
    let nufloor = 1e-10;
    for i in 0..n {
        let sinth = th[i].sin();
        let nubperp = EC * b[i] / ME / C / 2.0 / PI * sinth + nufloor;
        let nucmin = 1.5 * nubperp * gmin[i].powi(2);
        let nucmax = 1.5 * nubperp * gmax * gmax;
        let omega0 = nubperp * 2.0 * PI;
        let omega = nu[i] * 2.0 * PI;
        let xmin = nu[i] / nucmin;
        let xmax = nu[i] / nucmax;
        let a = (p[i] - 1.0) * nnth[i] / (gmin[i].powf(1.0 - p[i]) - gmax.powf(1.0 - p[i]));
        let (gfac, gafac) = get_synchpl_facs(t, xmin, xmax, p[i]);
        let jfac = a * EC * EC / C * f64::from(3.0f32.sqrt()) / 4.0
            * (3.0 * nubperp / 2.0 / nu[i]).powf((p[i] - 1.0) / 2.0)
            * nubperp;
        let ji = jfac * gfac;
        let afac = (2.0 * PI).powi(3) * a * EC * EC * 3.0f64.sqrt() * omega0 * (p[i] + 2.0)
            / 32.0
            / PI.powi(2)
            / ME
            / C
            / omega.powi(2)
            * (2.0 * omega / 3.0 / omega0).powf(-p[i] / 2.0);
        let ai = afac * gafac;
        out[i][0] = ji;
        out[i][4] = ai;
    }
    out
}

// ---------------------------------------------------------------------------
// Thermal synchrotron (upstream polsynchth, synchemis and their fitting
// functions; Huang et al. 2009, Shcherbakov 2008, Mahadevan et al. 1996).
// ---------------------------------------------------------------------------

/// Upstream `shffunc` (Shcherbakov 2008 fitting function F(X)).
pub fn shffunc(x: f64) -> f64 {
    2.011 * (-x.powf(1.035) / 4.7).exp()
        - (x / 2.0).cos() * (-x.powf(1.2) / 2.73).exp()
        - 0.011 * (-x / 47.2).exp()
}

/// Upstream `jffunc` (modified F(X) matching the Jones & Hardee limit).
pub fn jffunc(x: f64) -> f64 {
    let extraterm = (0.011 * (-x / 47.2).exp()
        - 2f64.powf(-1.0 / 3.0) / 3f64.powf(23.0 / 6.0) * PI * 1e4 * (x + 1e-16).powf(-8.0 / 3.0))
        * (0.5 + 0.5 * ((x.ln() - 120f64.ln()) / 0.1).tanh());
    2.011 * (-x.powf(1.035) / 4.7).exp()
        - (x / 2.0).cos() * (-x.powf(1.2) / 2.73).exp()
        - 0.011 * (-x / 47.2).exp()
        + extraterm
}

/// Upstream `shgmfunc` (modified Shcherbakov 2008 G(X)).
pub fn shgmfunc(x: f64) -> f64 {
    // The three fitted constants are default REAL in both native thermal models.
    f64::from(0.43793091_f32)
        * (1.0 + f64::from(0.00185777_f32) * x.powf(f64::from(1.50316886_f32))).ln()
}

/// Upstream `iix` (Mahadevan et al. 1996 fitting function).
pub fn iix(x: f64) -> f64 {
    2.5651
        * (1.0 + 1.92 / x.powf(1.0 / 3.0) + 0.9977 / x.powf(2.0 / 3.0))
        * (-1.8899 * x.powf(1.0 / 3.0)).exp()
}

/// Upstream `iqx`.
pub fn iqx(x: f64) -> f64 {
    2.5651
        * (1.0 + 0.93193 / x.powf(1.0 / 3.0) + 0.499873 / x.powf(2.0 / 3.0))
        * (-1.8899 * x.powf(1.0 / 3.0)).exp()
}

/// Upstream `ivx`.
pub fn ivx(x: f64) -> f64 {
    (1.81384 / x + 3.42319 / x.powf(2.0 / 3.0) + 0.0292545 / x.sqrt() + 2.03773 / x.powf(1.0 / 3.0))
        * (-1.8899 * x.powf(1.0 / 3.0)).exp()
}

/// Upstream `ipx` (Mahadevan et al. 1998 fitting function).
pub fn ipx(x: f64) -> f64 {
    4.0505 / (x.ln() / 6.0).exp()
        * (1.0 + 0.40 / x.sqrt().sqrt() + 0.5316 / x.sqrt())
        * (-1.8899 * (x.ln() / 3.0).exp()).exp()
}

// Shared by the two upstream thermal emission fits.
fn thermal_faraday(nu: f64, density: f64, field: f64, thetae: f64, angle: f64) -> (f64, f64) {
    use grtrans_core::bessel::{besselk, besselk0, besselk1};
    let sin_th = angle.sin();
    let wp2 = 4.0 * PI * density * EC * EC / ME;
    let omega0 = EC * field / ME / C;
    let xarg = thetae * (2.0f64.sqrt() * sin_th * (1e3 * omega0 / 2.0 / PI / nu)).sqrt();
    let (eps11m22, eps12);
    if thetae > 1e-2 {
        let k1k2 = besselk1(1.0 / thetae) / besselk(2, 1.0 / thetae);
        eps11m22 = jffunc(xarg) * wp2 * omega0 * omega0 / (2.0 * PI * nu).powi(4)
            * (k1k2 + 6.0 * thetae)
            * sin_th
            * sin_th;
        let step = 0.5 + 0.5 * ((thetae - 1.0) / 0.05).tanh();
        eps12 = wp2 * omega0 / (2.0 * PI * nu).powi(3)
            * (besselk0(1.0 / thetae) - step * shgmfunc(xarg))
            / besselk(2, 1.0 / thetae)
            * angle.cos();
    } else {
        eps11m22 = jffunc(xarg) * wp2 * omega0 * omega0 / (2.0 * PI * nu).powi(4)
            * (1.0 + 6.0 * thetae)
            * sin_th
            * sin_th;
        eps12 = wp2 * omega0 / (2.0 * PI * nu).powi(3) * angle.cos();
    }
    let rhov = 2.0 * PI * nu / C * eps12;
    let rhoq = 2.0 * PI * nu / 2.0 / C * eps11m22;
    (rhoq, rhov)
}

/// Pandya et al. (2016) thermal polarized synchrotron fit, upstream sympolemisth.
pub fn sympolemisth(nu: &[f64], n: &[f64], b: &[f64], t: &[f64], theta: &[f64]) -> Vec<[f64; 11]> {
    let mut out = vec![[0.0; 11]; nu.len()];
    for (i, row) in out.iter_mut().enumerate() {
        let thetae = K * t[i] / ME / C.powi(2) + 1e-10;
        let nuc = EC * b[i] / ME / C / 2.0 / PI + 1.0;
        let sin_th = theta[i].sin();
        let x = nu[i] / (2.0 / 9.0 * nuc * thetae.powi(2) * sin_th);
        let x_sixth = 2.0f64.powf(11.0 / 12.0) * x.powf(1.0 / 6.0);
        let temp_fit = thetae.powf(24.0 / 25.0);
        let q_ratio = (7.0 * temp_fit + 35.0) / (10.0 * temp_fit + 75.0);
        let factor = n[i] * EC.powi(2) / C * nuc * (-x.cbrt()).exp();
        let common = 2.0f64.sqrt() * PI / 27.0 * sin_th;
        row[0] = factor * common * (x.sqrt() + x_sixth).powi(2);
        row[1] = factor * common * (x.sqrt() + q_ratio * x_sixth).powi(2);
        row[3] = factor * (37.0 - 87.0 * (theta[i] - 28.0 / 25.0).sin()) / 100.0 / (thetae + 1.0)
            * (1.0 + (thetae.powf(3.0 / 5.0) / 25.0 + 0.7) * x.powf(9.0 / 25.0)).powf(5.0 / 3.0);
        let blackbody = planck_at(t[i], nu[i]);
        for q in [0, 1, 3] {
            row[q + 4] = row[q] / blackbody;
        }
        (row[8], row[10]) = thermal_faraday(nu[i], n[i], b[i], thetae, theta[i]);
    }
    out
}

/// Upstream `polsynchth`: polarized thermal synchrotron coefficients
/// (11 outputs per point).
pub fn polsynchth(nu: &[f64], n: &[f64], b: &[f64], t: &[f64], theta: &[f64]) -> Vec<[f64; 11]> {
    let np = nu.len();
    let mut out = vec![[0.0f64; 11]; np];
    let thetaemin = 1e-10;
    for i in 0..np {
        let thetae = K * t[i] / ME / C / C + thetaemin;
        let sin_th = theta[i].sin();
        let nuc = 3.0 * EC * b[i] * sin_th / 4.0 / PI / ME / C * thetae * thetae + 1.0;
        let xm = nu[i] / nuc;
        let ji = EC * EC / C / 3.0f64.sqrt() / 2.0 * n[i] / (thetae * thetae) * nu[i] * iix(xm);
        let jq = EC * EC / C / 3.0f64.sqrt() / 2.0 * n[i] / (thetae * thetae) * nu[i] * iqx(xm);
        let jv =
            4.0 * EC * EC / C / 3.0 / 3.0f64.sqrt() / theta[i].tan() * n[i] / 2.0 / thetae.powi(3)
                * nu[i]
                * ivx(xm);
        let ju = 0.0;
        let bnutnu = planck_at(t[i], nu[i]);
        let ai = ji / bnutnu;
        let aq = jq / bnutnu;
        let av = jv / bnutnu;
        let au = ju / bnutnu;
        let rhou = au;
        let (rhoq, rhov) = thermal_faraday(nu[i], n[i], b[i], thetae, theta[i]);
        out[i] = [ji, jq, ju, jv, ai, aq, au, av, rhoq, rhou, rhov];
    }
    out
}

/// Upstream `synchemis` (Mahadevan et al. 1996 unpolarized thermal
/// synchrotron; used by `SYNCHTHAV`).
pub fn synchemis(nu: &[f64], n: &[f64], b: &[f64], t: &[f64]) -> Vec<[f64; 11]> {
    let np = nu.len();
    let mut out = vec![[0.0f64; 11]; np];
    let thetaemin = 1e-10;
    for i in 0..np {
        let thetae = K * t[i] / ME / C2 + thetaemin;
        let nucrit = 3.0 * EC * b[i] / (4.0 * PI * ME * C) * thetae * thetae + 1.0;
        let xm = nu[i] / nucrit;
        let jnu = 4.43e-30 / 2.0 * nu[i] * n[i] * ipx(xm) / (thetae * thetae);
        let anu = if jnu.abs() > 0.0 {
            jnu / planck_at(t[i], nu[i])
        } else {
            0.0
        };
        out[i][0] = jnu;
        out[i][4] = anu;
    }
    out
}

/// Upstream `brememisHEROIC` (emis.f90): thermal bremsstrahlung emission and
/// absorption using the HEROIC relativistic fits. Only the intensity (col 0)
/// and absorption (col 4) are set; the polarized columns stay zero (upstream
/// leaves them unassigned, so BREMS is only well-defined for `neq==1`; we
/// zero them deterministically).
///
/// Reproduced upstream quirk: the proton mass is written `1.67219e-24` (an
/// `e`-exponent literal) and the fit coefficients are bare decimals
/// (`1.016`, `1.781`, ...), i.e. *single-precision* literals in Fortran.
/// They are rounded to f32 before being widened into the f64 expressions.
/// Using f32 literals here reproduces the upstream fixture bit-for-bit;
/// plain f64 literals differ by a systematic ~1.2e-7 (dominated by rho^2).
pub fn brememis_heroic(nu: &[f64], ne: &[f64], t: &[f64]) -> Vec<[f64; 11]> {
    let mut out = vec![[0.; 11]; nu.len()];
    brememis_heroic_into(nu, ne, t, &mut out);
    out
}

/// Write HEROIC intensity emission and absorption, preserving other columns.
pub fn brememis_heroic_into(nu: &[f64], ne: &[f64], t: &[f64], out: &mut [[f64; 11]]) {
    assert_eq!(out.len(), nu.len());
    assert_eq!(ne.len(), nu.len());
    assert_eq!(t.len(), nu.len());
    let np = nu.len();
    let epsilon = 1e-32;
    // single-precision literals (see the doc comment)
    let mp = 1.67219e-24f32 as f64;
    let (c1016, c1781, c134) = (1.016f32 as f64, 1.781f32 as f64, 1.34f32 as f64);
    let (c11, c125) = (1.1f32 as f64, 1.25f32 as f64);
    let (c1432, c1123, c048, c15) = (
        1.432f32 as f64,
        1.123f32 as f64,
        0.48f32 as f64,
        1.5f32 as f64,
    );
    let (c1328, c128) = (1.328f32 as f64, 1.28f32 as f64);
    for i in 0..np {
        let temp = t[i];
        let rho = ne[i] * mp;
        let sqrtt = temp.sqrt();
        let thetae = K * temp / ME / C2;
        let sqrtthetae = thetae.sqrt();
        let tempfactor = 1.0 / (sqrtt + (1e5 / temp).powi(10)) + epsilon;
        let arg = H * nu[i] / (K * temp);
        let (fei, fee) = if thetae < 1.0 {
            (
                c1016 * sqrtthetae * (1.0 + c1781 * thetae.powf(c134)),
                thetae
                    * sqrtthetae
                    * (1.0 + c11 * thetae + thetae * thetae * (1.0 - c125 * sqrtthetae)),
            )
        } else {
            (
                c1432 * thetae * ((c1123 * thetae + c048).ln() + c15),
                c1328 * thetae * ((c1123 * thetae).ln() + c128),
            )
        };
        let anu = if arg > 100.0 {
            0.0
        } else {
            let x = if arg < f64::from(1e-8_f32) {
                arg
            } else {
                1.0 - (-arg).exp()
            };
            (1.10e61 / sqrtt) * rho * rho * fei * x * tempfactor / nu[i].powi(3)
                + (1.14e51 / sqrtt / temp) * rho * rho * fee * x * tempfactor / nu[i].powi(2)
        };
        let jnu = anu * planck_at(temp, nu[i]);
        out[i][0] = jnu;
        out[i][4] = anu;
    }
}

/// Standalone GRay free-free approximation from emis.f90. This writes the
/// scalar emission and absorption columns in a caller-provided Stokes buffer.
pub fn brememis_gray(nu: &[f64], ne: &[f64], t: &[f64], out: &mut [[f64; 11]]) {
    let epsilon = 1e-32;
    let con1 = (3. / PI).sqrt();
    // The original evaluates these logarithms with default-real literals.
    let con2 = f64::from((4.0_f32 / 1.7810724).ln());
    let con4 = f64::from((4.0_f32 / 1.7810973_f32.powf(2.5)).ln());
    assert_eq!(nu.len(), out.len());
    assert_eq!(ne.len(), out.len());
    assert_eq!(t.len(), out.len());
    for (i, coeff) in out.iter_mut().enumerate() {
        let temperature = t[i] + 100.;
        let x = K * temperature / 2.178741e-11;
        let y = H * nu[i] / (K * temperature);
        let gaunt = if x > 1. {
            if y > 1. {
                con1 / y.sqrt()
            } else {
                con1 * (con2 - (y + epsilon).ln())
            }
        } else if x * y > 1. {
            con2 / (x.sqrt() * y.sqrt())
        } else if y > x.sqrt() {
            1.
        } else {
            con1 * (con4 + (x.sqrt() / (y + epsilon)).ln())
        };
        let j = f64::from(6.38e-38_f32) * ne[i] * ne[i] * gaunt.max(epsilon)
            / (temperature.sqrt() * y.exp() + epsilon)
            / (4. * PI);
        coeff[0] = j;
        coeff[4] = if j.abs() > 0. {
            j / planck_at(t[i], nu[i])
        } else {
            0.
        };
    }
}
