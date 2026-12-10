//! Semi-analytic jet model of Broderick & Loeb (2009).
//!
//! Direct translation of `fluid_model_ffjet.f90` (upstream GRTRANS). The
//! model reads a Fortran-unformatted binary grid (nx = nx1*nx2, r fastest)
//! and bilinearly interpolates rho, internal energy, field components and
//! velocities; the four-velocity is reconstructed with the (single
//! precision, as resolved by gfortran for the mixed-kind call) inverse LNRF
//! transform.
//!
//! Note: gfortran resolves the upstream mixed-kind `kerr_metric(zr,
//! real(th), a)` call to the single-precision overload, so the metric used
//! for bmag and the four-velocity is computed in f32 and widened; the Rust
//! port reproduces that.

use super::records::{invalid, Records};
use grtrans_core::four_vector::FourVector;
use grtrans_core::interpolate::bilin_f32;
use grtrans_core::kerr::{blmetric_cov_f32, lnrf_frame_inv_f32};
use std::{io, path::Path};

/// Upstream module state (grids and fluid arrays).
#[derive(Clone, Debug, Default)]
pub struct FfjetData {
    pub nx1: usize,
    pub nx2: usize,
    pub rc_arr: Vec<f32>,
    pub thc_arr: Vec<f32>,
    pub phc_arr: Option<Vec<f32>>,
    pub aux1_arr: Option<Vec<f32>>,
    pub aux2_arr: Option<Vec<f32>>,
    pub rho_arr: Vec<f32>,
    pub p_arr: Vec<f32>,
    pub u0_arr: Vec<f32>,
    pub vr_arr: Vec<f32>,
    pub vth_arr: Vec<f32>,
    pub vph_arr: Vec<f32>,
    pub b0_arr: Vec<f32>,
    pub br_arr: Vec<f32>,
    pub bth_arr: Vec<f32>,
    pub bph_arr: Vec<f32>,
}

impl FfjetData {
    /// Allocate the original independent coordinate and fluid arrays. The
    /// optional azimuth array has one entry per coordinate. Both auxiliary
    /// fields have one entry per fluid cell.
    pub fn allocate(coordinates: usize, cells: usize, auxiliary: bool, azimuth: bool) -> Self {
        let side = coordinates.isqrt();
        Self {
            nx1: side,
            nx2: side,
            rc_arr: vec![0.; coordinates],
            thc_arr: vec![0.; coordinates],
            phc_arr: azimuth.then(|| vec![0.; coordinates]),
            rho_arr: vec![0.; cells],
            p_arr: vec![0.; cells],
            u0_arr: vec![0.; cells],
            vr_arr: vec![0.; cells],
            vth_arr: vec![0.; cells],
            vph_arr: vec![0.; cells],
            b0_arr: vec![0.; cells],
            br_arr: vec![0.; cells],
            bth_arr: vec![0.; cells],
            bph_arr: vec![0.; cells],
            aux1_arr: auxiliary.then(|| vec![0.; cells]),
            aux2_arr: auxiliary.then(|| vec![0.; cells]),
        }
    }

    /// Release required and optional arrays, as in `del_ffjet_data`.
    pub fn release(&mut self) {
        *self = Self::default();
    }
}

/// Read a square FFJET dump using the original five sequential records.
/// Four-byte markers may be little- or big-endian and records may be split.
/// The format assigns no pressure. Rust initializes that field to zero.
pub fn read_ffjet(path: &Path) -> io::Result<FfjetData> {
    let bytes = std::fs::read(path)?;
    Records::detect(&bytes, |mut records| {
        let header = records.logical_prefix(8)?;
        let cells = records.u32(header[4..8].try_into().unwrap()) as i32;
        if cells < 4 {
            return Err(invalid("FFJET requires at least a 2x2 grid"));
        }
        let cells = cells as usize;
        let side = cells.isqrt();
        if side * side != cells {
            return Err(invalid("FFJET grid is not square"));
        }
        let byte_count = |columns: usize| {
            cells
                .checked_mul(columns * 4)
                .ok_or_else(|| invalid("FFJET record size overflows"))
        };
        // Verify lengths before allocating the grid described by the header.
        let coordinates = records.logical_prefix(byte_count(3)?)?;
        let magnetic = records.logical_prefix(byte_count(5)?)?;
        let velocity = records.logical_prefix(byte_count(4)?)?;
        let auxiliary = records.logical_prefix(byte_count(2)?)?;
        let mut grid = FfjetData::allocate(cells, cells, true, false);
        let copy = |payload: &[u8], targets: &mut [&mut [f32]]| {
            for (source, target) in payload.as_chunks::<4>().0.chunks_exact(cells).zip(targets) {
                for (&word, value) in source.iter().zip(target.iter_mut()) {
                    *value = f32::from_bits(records.u32(word));
                }
            }
        };
        copy(
            &coordinates,
            &mut [&mut grid.rc_arr, &mut grid.thc_arr, &mut grid.rho_arr],
        );
        // The first magnetic column is a temporary in the original reader.
        copy(
            &magnetic[cells * 4..],
            &mut [
                &mut grid.b0_arr,
                &mut grid.br_arr,
                &mut grid.bth_arr,
                &mut grid.bph_arr,
            ],
        );
        copy(
            &velocity,
            &mut [
                &mut grid.u0_arr,
                &mut grid.vr_arr,
                &mut grid.vth_arr,
                &mut grid.vph_arr,
            ],
        );
        copy(
            &auxiliary,
            &mut [
                grid.aux1_arr.as_mut().unwrap(),
                grid.aux2_arr.as_mut().unwrap(),
            ],
        );
        Ok(grid)
    })
}

/// Read a jet dump, preserving the original infallible convenience interface.
pub fn initialize_ffjet_model(path: &Path) -> FfjetData {
    read_ffjet(path)
        .unwrap_or_else(|error| panic!("cannot read FFJET dump {}: {error}", path.display()))
}

/// Upstream `ffjet_vals`: interpolate the jet solution at each point.
/// Returns `(rho, p, bmag, u, b)` per point.
pub fn ffjet_vals(
    data: &FfjetData,
    x0: &[FourVector],
    a: f32,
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
    let umax = (nx2 - 1) as i32;
    let uniqr = &data.rc_arr[..nx1];
    let log_min = uniqr[0].ln();
    let log_max = uniqr[nx1 - 1].ln();
    let theta_at = |i: usize| data.thc_arr[i * nx1];

    let mut rho = vec![0.0f32; npts];
    let mut p = vec![0.0f32; npts];
    let mut bmag = vec![0.0f32; npts];
    let mut u = vec![FourVector::flat([0.0; 4]); npts];
    let mut b = vec![FourVector::flat([0.0; 4]); npts];

    for i in 0..npts {
        // upstream: zm = cos(theta) stored in a default real; x2 = acos(|zm|)
        // in single precision; zr = x0%data(2) stored in a default real
        let zm = (x0[i].data[2] as f32).cos();
        let x2 = zm.abs().acos();
        let zr = x0[i].data[1] as f32;
        let x1 = zr.ln();
        let mut lx1 = ((x1 - log_min) / (log_max - log_min) * (nx1 as f32 - 1.0)) as i32 + 1;
        let mut lx2 = ((x2 - theta_at(0)) / (theta_at(nx2 - 1) - theta_at(0)) * (nx2 as f32 - 1.0))
            as i32
            + 1;
        // upstream clamps lx2 only; lx1 is clamped here for memory safety
        // (out-of-range rays read arbitrary in-bounds memory upstream)
        lx1 = lx1.clamp(1, nx1 as i32 - 1);
        lx2 = lx2.clamp(1, umax);
        let ux1 = lx1 + 1;
        let ux2 = lx2 + 1;
        let td = (x2 - theta_at((lx2 - 1) as usize))
            / (theta_at((ux2 - 1) as usize) - theta_at((lx2 - 1) as usize));
        let rd = (zr - uniqr[(lx1 - 1) as usize])
            / (uniqr[(ux1 - 1) as usize] - uniqr[(lx1 - 1) as usize]);
        let x1l = lx1 - 1;
        let x1u = ux1 - 1;
        let x2l = (lx2 - 1) * nx1 as i32;
        let x2u = (ux2 - 1) * nx1 as i32;
        let idx = [
            (x1l + x2l) as usize,
            (x1l + x2u) as usize,
            (x1u + x2l) as usize,
            (x1u + x2u) as usize,
        ];
        let get4 =
            |arr: &[f32]| -> [f32; 4] { [arr[idx[0]], arr[idx[1]], arr[idx[2]], arr[idx[3]]] };
        let bil = |v: [f32; 4]| -> f32 { bilin_f32(v[0], v[1], v[2], v[3], rd, td) };
        let inside = x1 > log_min;
        let rho_v = bil(get4(&data.rho_arr));
        rho[i] = if inside { rho_v } else { 0.0 };
        let p_v = bil(get4(&data.p_arr));
        p[i] = if inside { p_v } else { 1.0 };
        let vrl0 = if inside { bil(get4(&data.vr_arr)) } else { 0.0 };
        let vtl0 = if inside {
            bil(get4(&data.vth_arr))
        } else {
            1.0
        };
        let vpl0 = if inside {
            bil(get4(&data.vph_arr))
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
        // metric for bmag: upstream call kerr_metric(zr, real(th), a) with
        // all-default-real arguments resolves to the single-precision
        // overload; values are widened to f64 for the four-vector storage
        let metric = blmetric_cov_f32(zr, x0[i].data[2] as f32, a);
        b[i].assign_metric(metric);
        let bdotb = b[i].dot(&b[i]);
        bmag[i] = (bdotb as f32).max(0.0).sqrt();
        // four-velocity: inverse LNRF transform (single precision)
        let (vr0, vth0, vph0) = lnrf_frame_inv_f32(vrl0, vtl0, vpl0, zr, a, x0[i].data[2] as f32);
        u[i].data[1] = u[i].data[0] * vr0 as f64;
        u[i].data[2] = u[i].data[0] * vth0 as f64;
        u[i].data[3] = u[i].data[0] * vph0 as f64;
        u[i].assign_metric(metric);
    }
    (rho, p, bmag, u, b)
}
