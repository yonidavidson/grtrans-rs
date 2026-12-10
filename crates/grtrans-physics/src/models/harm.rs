//! HARM GRMHD dump reader and interpolation.
//!
//! Direct translation of `fluid_model_harm.f90` (upstream GRTRANS) and the
//! `get_harm_fluidvars` / `convert_fluidvars_harm` / `scale_sim_units`
//! routines from `fluid.f90`. A snapshot window follows the upstream
//! look-back convention for time-dependent rays.
//!
//! The data file is a formatted HARM dump (34 fields per cell, `nx2` cells
//! per radial block). Columns (1-based): 1-4 = x1, x2, r, theta; 5 = rho;
//! 6 = pressure; 14-17 = u^t, u^r, u^theta, u^phi (MKS); 22-25 = b^t, b^r,
//! b^theta, b^phi (MKS); 34 = sqrt(-g).

use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use grtrans_core::constants::G as GC;
use grtrans_core::constants::{C2, K, MP, MSUN, PI};
use grtrans_core::formatted::{read_real_record, read_real_vec};
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{
    blmetric_cov, blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32, uks2ubl,
};
use grtrans_core::math::zbrent;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Upstream module state for HARM.
#[derive(Clone, Debug, Default)]
pub struct HarmData {
    pub time: f64,
    pub nx1: usize,
    pub nx2: usize,
    pub x1_arr: Vec<f32>,
    pub x2_arr: Vec<f32>,
    pub r_arr: Vec<f32>,
    pub th_arr: Vec<f32>,
    pub rho_arr: Vec<f32>,
    pub p_arr: Vec<f32>,
    /// BL u^t from the dump
    pub u0_arr: Vec<f32>,
    /// LNRF velocity components (computed on load, as upstream)
    pub vrl_arr: Vec<f32>,
    pub vtl_arr: Vec<f32>,
    pub vpl_arr: Vec<f32>,
    pub b0_arr: Vec<f32>,
    pub br_arr: Vec<f32>,
    pub bth_arr: Vec<f32>,
    pub bph_arr: Vec<f32>,
    pub h: f32,
    pub asim: f32,
    /// adiabatic index from the header (header(11)); the dump's pressure
    /// column is converted via p_arr = p*(gam-1) as upstream
    pub gam: f32,
}

/// Transform a four-vector from the 2D HARM grid to Kerr–Schild spherical
/// components. Omitting h selects the upstream default of 0.3.
pub fn grid_vector_to_ks(mut vector: FourVector, r: f32, x2: f32, h: Option<f32>) -> FourVector {
    let h = h.unwrap_or(0.3);
    let dthdx2 = (PI * (1. + f64::from(1. - h) * (2. * PI * f64::from(x2)).cos())) as f32;
    vector.data[1] *= f64::from(r);
    vector.data[2] *= f64::from(dthdx2);
    vector
}

/// Residual of the original HARM polar map (findx2harm).
pub fn polar_residual(x2: f64, theta: f64, h: f64) -> f64 {
    theta - PI * x2 - 0.5 * (1. - h) * (2. * PI * x2).sin()
}

/// Map a positive radius and a polar angle in [0, π] to HARM grid coordinates.
/// The inversion uses the original tolerance. The south pole maps to x2=1
/// when its single-precision angle rounds just above the double-precision π.
pub fn grid_coordinates(r: f32, theta: f32, h: f32) -> [f32; 2] {
    let x2 = if theta == std::f32::consts::PI {
        1.
    } else {
        zbrent(
            |x| polar_residual(x, f64::from(theta), f64::from(h)),
            0.,
            1.,
            1e-6,
        ) as f32
    };
    [r.ln(), x2]
}

/// Read the HARM dump (single snapshot).
pub fn initialize_harm_model(path: &Path) -> HarmData {
    read_harm_snapshot(path, None, None)
        .unwrap_or_else(|err| panic!("HARM dump {}: {err}", path.display()))
}

/// Grid and equation-of-state values read by read_harm_data_header.
#[derive(Debug, Clone, Copy)]
pub struct Header {
    pub time: f64,
    pub nx1: usize,
    pub nx2: usize,
    pub start: [f32; 2],
    pub spacing: [f32; 2],
    pub asim: f32,
    pub gam: f32,
    pub h: f32,
}
impl Header {
    pub fn read(reader: &mut impl BufRead) -> Result<Self, String> {
        let mut values = [0.; 26];
        read_real_record(reader, &mut values, false).map_err(|e| format!("HARM header: {e}"))?;
        Self::from_fields(&values)
    }
    fn from_fields(v: &[f64; 26]) -> Result<Self, String> {
        let dimension = |x: f64| {
            if x.fract() != 0. || !(2.0..=f64::from(i32::MAX)).contains(&x) {
                return Err("invalid HARM grid dimensions".to_owned());
            }
            Ok(x as usize)
        };
        Ok(Self {
            time: v[0],
            nx1: dimension(v[1])?,
            nx2: dimension(v[2])?,
            start: [v[3] as f32, v[4] as f32],
            spacing: [v[5] as f32, v[6] as f32],
            asim: v[9] as f32,
            gam: v[10] as f32,
            h: v[24] as f32,
        })
    }
    fn check_spin(&self, camera: Option<f64>) -> Result<(), String> {
        if let Some(spin) = camera {
            // The upstream literal 1e-4 is single precision before promotion.
            if !((f64::from(self.asim) - spin).abs() <= f64::from(1e-4_f32)) {
                return Err(format!(
                    "HARM header spin {} differs from camera spin {spin}",
                    self.asim
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn from_path(path: &str) -> Result<Option<Self>, String> {
        if path.is_empty() {
            return Ok(None);
        }
        let file = std::fs::File::open(path).map_err(|e| format!("HARM header {path}: {e}"))?;
        Self::read(&mut BufReader::new(file))
            .map(Some)
            .map_err(|e| format!("{path}: {e}"))
    }
}

pub(crate) fn read_harm_snapshot(
    path: &Path,
    grid: Option<Header>,
    spin: Option<f64>,
) -> Result<HarmData, String> {
    if let Some(header) = grid {
        header.check_spin(spin)?;
    }
    let file = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut reader = BufReader::new(file);
    let mut fields = [0.; 26];
    read_real_record(&mut reader, &mut fields, false)
        .map_err(|e| format!("HARM dump {} header: {e}", path.display()))?;
    let time = fields[0];
    if !time.is_finite() {
        return Err(format!("invalid HARM time in {}", path.display()));
    }
    let Header {
        nx1,
        nx2,
        asim,
        gam,
        h,
        ..
    } = match grid {
        Some(metadata) => metadata,
        None => {
            let header =
                Header::from_fields(&fields).map_err(|e| format!("{}: {e}", path.display()))?;
            header.check_spin(spin)?;
            header
        }
    };
    nx1.checked_mul(nx2).ok_or("HARM grid size overflow")?;
    let width = 34_usize
        .checked_mul(nx2)
        .ok_or("HARM polar column size overflow")?;
    let mut data = HarmData {
        time,
        nx1,
        nx2,
        h,
        asim,
        gam,
        ..Default::default()
    };
    let mut column = Vec::new();
    for radial in 0..nx1 {
        read_real_vec(&mut reader, width, &mut column)
            .map_err(|e| format!("HARM dump {} radial column {radial}: {e}", path.display()))?;
        for v in column.as_chunks::<34>().0 {
            data.x1_arr.push(v[0] as f32);
            data.x2_arr.push(v[1] as f32);
            data.r_arr.push(v[2] as f32);
            data.th_arr.push(v[3] as f32);
            data.rho_arr.push(v[4] as f32);
            data.p_arr.push((v[5] * f64::from(gam - 1.)) as f32);
            // Transform the original double-precision vectors before storing the
            // single-precision Boyer–Lindquist fields and LNRF velocity.
            let r = v[2] as f32;
            let th = v[3] as f32;
            let to_bl = |components: &[f64]| {
                let vector = FourVector::flat(components.try_into().unwrap());
                let ks = grid_vector_to_ks(vector, r, v[1] as f32, Some(h));
                uks2ubl(&ks, f64::from(r), f64::from(asim)).data
            };
            let u = to_bl(&v[13..17]);
            let b = to_bl(&v[21..25]);
            let (vr, vt, vp) = lnrf_frame_f32(
                (u[1] / u[0]) as f32,
                (u[2] / u[0]) as f32,
                (u[3] / u[0]) as f32,
                r,
                asim,
                th,
            );
            data.u0_arr.push(u[0] as f32);
            data.vrl_arr.push(vr);
            data.vtl_arr.push(vt);
            data.vpl_arr.push(vp);
            data.b0_arr.push(b[0] as f32);
            data.br_arr.push(b[1] as f32);
            data.bth_arr.push(b[2] as f32);
            data.bph_arr.push(b[3] as f32);
        }
    }
    Ok(data)
}

/// Upstream `harm_vals` for a single snapshot: interpolate the fluid
/// variables at each point. Returns `(rho, p, bmag, u, b)`.
pub fn harm_vals(
    data: &HarmData,
    x0: &[FourVector],
    a: f32,
) -> (
    Vec<f32>,
    Vec<f32>,
    Vec<f32>,
    Vec<FourVector>,
    Vec<FourVector>,
) {
    sample_harm(data, x0, a, None)
}

fn sample_harm(
    data: &HarmData,
    x0: &[FourVector],
    a: f32,
    series: Option<&HarmSeries>,
) -> (
    Vec<f32>,
    Vec<f32>,
    Vec<f32>,
    Vec<FourVector>,
    Vec<FourVector>,
) {
    let nx1 = data.nx1;
    let nx2 = data.nx2;
    let npts = x0.len();
    let uniqx2: Vec<f32> = data.x2_arr[0..nx2].to_vec();
    let uniqx1: Vec<f32> = (0..nx1).map(|i| data.x1_arr[i * nx2]).collect();
    let uniqr: Vec<f32> = uniqx1.iter().map(|v| v.exp()).collect();
    let uniqth: Vec<f32> = uniqx2
        .iter()
        .map(|v| PI as f32 * v + (1.0 - data.h) / 2.0 * (2.0 * PI as f32 * v).sin())
        .collect();

    let mut rho = vec![0.0f32; npts];
    let mut p = vec![0.0f32; npts];
    let mut bmag = vec![0.0f32; npts];
    let mut u = vec![FourVector::flat([0.0; 4]); npts];
    let mut b = vec![FourVector::flat([0.0; 4]); npts];

    let window_time = series.and_then(|s| s.window.reference_time(x0, a).map(|t| (&s.window, t)));
    for i in 0..npts {
        let zr = x0[i].data[1] as f32;
        let theta = x0[i].data[2] as f32;
        let [x1, x2] = grid_coordinates(zr, theta, data.h);
        let mut lx1 = ((x1 - uniqx1[0]) / (uniqx1[nx1 - 1] - uniqx1[0]) * (nx1 as f32 - 1.0))
            .floor() as i32
            + 1;
        let mut lx2 = ((x2 - uniqx2[0]) / (uniqx2[nx2 - 1] - uniqx2[0]) * (nx2 as f32 - 1.0))
            .floor() as i32
            + 1;
        // upstream clamps lx2/ux2 only; lx1 is clamped here for memory
        // safety (out-of-grid rays read arbitrary in-bounds memory upstream)
        lx1 = lx1.clamp(1, nx1 as i32 - 1);
        lx2 = lx2.max(1);
        let ux1 = lx1 + 1;
        let mut ux2 = lx2 + 1;
        if ux2 > nx2 as i32 {
            ux2 = nx2 as i32;
        }
        // pole handling
        let dth = if ux2 != lx2 {
            uniqth[(ux2 - 1) as usize] - uniqth[(lx2 - 1) as usize]
        } else {
            uniqth[0]
        };
        let td = (theta - uniqth[(lx2 - 1) as usize]).abs() / dth;
        let mut rd = (zr - uniqr[(lx1 - 1) as usize])
            / (uniqr[(ux1 - 1) as usize] - uniqr[(lx1 - 1) as usize]);
        // inside the horizon-adjacent zone: nearest neighbour
        if uniqr[(lx1 - 1) as usize] <= 1.0 + (1.0 - a * a).sqrt() {
            rd = 1.0;
        }
        let x2l = lx2 - 1;
        let x2u = ux2 - 1;
        let x1l = (lx1 - 1) * nx2 as i32;
        let x1u = (ux1 - 1) * nx2 as i32;
        let idx = [
            (x1l + x2l) as usize,
            (x1l + x2u) as usize,
            (x1u + x2l) as usize,
            (x1u + x2u) as usize,
        ];
        let bil = |v: [f32; 4]| -> f32 {
            let w1 = v[0] * (1.0 - td) + v[1] * td;
            let w2 = v[2] * (1.0 - td) + v[3] * td;
            w1 * (1.0 - rd) + w2 * rd
        };
        let get4 =
            |arr: &[f32]| -> [f32; 4] { [arr[idx[0]], arr[idx[1]], arr[idx[2]], arr[idx[3]]] };
        let inside = x1 > uniqx1[0];
        // Upstream computes a fractional time distance, then sets the temporal
        // interpolation weight to zero. Spatial interpolation stays bilinear.
        let data = window_time.map_or(data, |(window, start)| {
            window.for_point(&x0[i], a, start, 1e-8)
        });
        let rho_v = bil(get4(&data.rho_arr));
        rho[i] = if inside { rho_v } else { 0.0 };
        let p_v = bil(get4(&data.p_arr));
        p[i] = if inside { p_v } else { 1.0 };
        let vrl0 = if inside {
            bil(get4(&data.vrl_arr))
        } else {
            0.0
        };
        let vtl0 = if inside {
            bil(get4(&data.vtl_arr))
        } else {
            1.0
        };
        let vpl0 = if inside {
            bil(get4(&data.vpl_arr))
        } else {
            0.0
        };
        for (c, arr) in [
            (0usize, &data.b0_arr),
            (1, &data.br_arr),
            (2, &data.bth_arr),
            (3, &data.bph_arr),
        ] {
            let v = bil(get4(arr));
            b[i].data[c] = if inside { v as f64 } else { 1.0 };
        }
        let u0_v = bil(get4(&data.u0_arr));
        u[i].data[0] = if inside { u0_v as f64 } else { 1.0 };
        // metric for bmag (single-precision overload as gfortran resolves it)
        let metric = blmetric_cov_f32(zr, theta, a);
        b[i].assign_metric(metric);
        let bdotb = b[i].dot(&b[i]);
        bmag[i] = bdotb.max(0.0).sqrt() as f32;
        // four-velocity from the interpolated LNRF velocities
        let (vr0, vth0, vph0) = lnrf_frame_inv_f32(vrl0, vtl0, vpl0, zr, a, theta);
        u[i].data[1] = u[i].data[0] * vr0 as f64;
        u[i].data[2] = u[i].data[0] * vth0 as f64;
        u[i].data[3] = u[i].data[0] * vph0 as f64;
        let metric64 = blmetric_cov(zr as f64, theta as f64, a as f64);
        u[i].assign_metric(metric64);
    }
    (rho, p, bmag, u, b)
}

/// Upstream `get_harm_fluidvars`.
pub fn get_harm_fluidvars(data: &HarmData, x0: &[FourVector], a: f32, f: &mut crate::fluid::Fluid) {
    let (rho, p, bmag, u, b) = harm_vals(data, x0, a);
    f.rho = rho;
    f.p = p;
    f.bmag = bmag;
    f.u = u;
    f.b = b;
}

impl TimedSnapshot for HarmData {
    const MODEL: &'static str = "HARM";
    fn time(&self) -> Option<f64> {
        Some(self.time)
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.nx1 == other.nx1
            && self.nx2 == other.nx2
            && self.x1_arr == other.x1_arr
            && self.x2_arr == other.x2_arr
            && self.h == other.h
            && self.asim == other.asim
    }
}

/// Rolling HARM snapshot window, newest first. Cloned ray states share the data.
#[derive(Clone, Debug)]
pub struct HarmSeries {
    window: SnapshotWindow<HarmData>,
    prefix: String,
    header: Option<Header>,
    spin: Option<f64>,
}

impl HarmSeries {
    pub fn load(prefix: &str, index: i32, count: i32) -> Result<Self, String> {
        Self::with_header(prefix, index, count, None, None)
    }
    pub(crate) fn with_header(
        prefix: &str,
        index: i32,
        count: i32,
        header: Option<Header>,
        spin: Option<f64>,
    ) -> Result<Self, String> {
        let window = SnapshotWindow::load(index, count, |i| Self::read(prefix, i, header, spin))?;
        Ok(Self {
            window,
            prefix: prefix.into(),
            header,
            spin,
        })
    }

    fn read(
        prefix: &str,
        index: i32,
        header: Option<Header>,
        spin: Option<f64>,
    ) -> Result<HarmData, String> {
        read_harm_snapshot(Path::new(&format!("{prefix}{index:03}")), header, spin)
    }

    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window
            .advance(dt, |i| Self::read(&self.prefix, i, self.header, self.spin))
    }

    pub fn fluid_vars(&self, x: &[FourVector], a: f32, f: &mut crate::fluid::Fluid) {
        (f.rho, f.p, f.bmag, f.u, f.b) = sample_harm(self.window.newest(), x, a, Some(self));
    }
}

/// Upstream `scale_sim_units`: code units -> cgs.
#[allow(clippy::too_many_arguments)]
pub fn scale_sim_units(
    mbh: f64,
    mdotcgs: f64,
    mdot: f64,
    rho: &[f32],
    p: &[f32],
    bmag: &[f32],
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = rho.len();
    let lcgs = GC * mbh * MSUN / C2;
    let tcgs = lcgs / grtrans_core::constants::C;
    let mut ncgs = vec![0.0f64; n];
    let mut bcgs = vec![0.0f64; n];
    let mut tempcgs = vec![0.0f64; n];
    for i in 0..n {
        let rhocgs = mdotcgs / mdot / lcgs.powi(3) * tcgs * (rho[i] as f64);
        ncgs[i] = rhocgs / MP;
        let pcgs = (p[i] as f64) * rhocgs / (rho[i] as f64) * C2;
        tempcgs[i] = pcgs / ncgs[i] / K;
        bcgs[i] = (bmag[i] as f64) * (rhocgs / (rho[i] as f64)).sqrt() * grtrans_core::constants::C;
        bcgs[i] *= (4.0 * PI).sqrt();
    }
    (ncgs, bcgs, tempcgs)
}
