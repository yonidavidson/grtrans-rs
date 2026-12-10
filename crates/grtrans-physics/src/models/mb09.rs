//! McKinney–Blandford 2009 sequential grid and snapshot exports.
use super::records::{invalid, Records};
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use super::{harm::scale_sim_units, powerlaw::monika_e};
use crate::fluid::{Fluid, FluidArgs, SourceParams};
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{
    bl2ks_phi, blmetric_cov, blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32,
};
use grtrans_core::math::zbrent;
use std::{
    f64::consts::{PI, TAU},
    fs, io,
    sync::Arc,
};

fn log_radius(x: f64) -> f64 {
    x + (x - 25.).max(0.).powi(10)
}
fn radius(x: f64) -> f64 {
    log_radius(x).exp()
}
fn theta(x: f64, r: f64) -> f64 {
    let g = -f64::from(0.3_f32) * (0.5 + ((r - 80.) / 20.).atan() / PI);
    let h = 2. - f64::from(1.3_f32) * (r / f64::from(2.8_f32)).powf(g);
    if x < 0.5 {
        PI * x + (1. - h) * 0.5 * (TAU * x).sin()
    } else {
        PI * x - (1. - h) * 0.5 * (TAU * (1. - x)).sin()
    }
}

#[derive(Debug)]
struct Grid {
    axes: [Vec<f64>; 3],
    radii: Vec<f64>,
    cells: usize,
}
impl Grid {
    fn read(path: &str) -> io::Result<Self> {
        let bytes = fs::read(path)?;
        let mut records = Records::new(&bytes, 12)?;
        let words = records.record(12)?.as_chunks::<4>().0;
        let dims: [usize; 3] = std::array::from_fn(|i| records.u32(words[i]) as usize);
        if dims.iter().any(|&n| n < 2) {
            return Err(invalid("MB09 needs at least two cells per axis"));
        }
        let cells = dims
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or_else(|| invalid("grid size overflow"))?;
        let length = cells
            .checked_mul(8)
            .ok_or_else(|| invalid("grid size overflow"))?;
        let mut axes = [Vec::new(), Vec::new(), Vec::new()];
        for (axis, stride) in [1, dims[0], dims[0] * dims[1]].into_iter().enumerate() {
            let words = records.record(length)?.as_chunks::<8>().0;
            let values: Vec<_> = (0..dims[axis])
                .map(|i| records.f64(words[i * stride]))
                .collect();
            if !values.iter().all(|x| x.is_finite()) || values.windows(2).any(|p| p[1] <= p[0]) {
                return Err(invalid("MB09 grid axes must increase"));
            }
            if words
                .iter()
                .enumerate()
                .any(|(i, &w)| records.f64(w) != values[(i / stride) % dims[axis]])
            {
                return Err(invalid(
                    "MB09 grid must be separable in modified Kerr–Schild coordinates",
                ));
            }
            axes[axis] = values;
        }
        let radii = axes[0].iter().copied().map(radius).collect();
        Ok(Self { axes, radii, cells })
    }
}

enum VelocityFrame {
    Local,
    Raw,
}

#[derive(Clone, Debug)]
struct Snapshot {
    index: i32,
    // rho, p, three velocity columns in the requested frame, four magnetic components, and u^t
    cells: Vec<[f32; 10]>,
}
impl Snapshot {
    fn read(
        grid: &Grid,
        prefix: &str,
        index: i32,
        a: f64,
        frame: VelocityFrame,
    ) -> Result<Self, String> {
        let path = format!("{prefix}{index:04}.bin");
        let read = || -> io::Result<Self> {
            let bytes = fs::read(&path)?;
            let mut records = Records::new(&bytes, 4)?;
            let count = records.record(4)?.try_into().unwrap();
            let count = records.u32(count) as usize;
            if grid.cells.checked_mul(9) != Some(count) {
                return Err(invalid("MB09 snapshot count differs from grid"));
            }
            let words = records
                .record(
                    count
                        .checked_mul(4)
                        .ok_or_else(|| invalid("snapshot size overflow"))?,
                )?
                .as_chunks::<4>()
                .0;
            let nx = grid.radii.len();
            let ny = grid.axes[1].len();
            let mut cells = Vec::with_capacity(grid.cells);
            for i in 0..grid.cells {
                let field = |k: usize| f32::from_bits(records.u32(words[k * grid.cells + i]));
                let r = grid.radii[i % nx];
                let th = theta(grid.axes[1][i / nx % ny], r);
                let m = blmetric_cov(r, th, a).0.map(|v| v as f32);
                let (vr, vt, vp) = (field(2), field(3), field(4));
                let norm =
                    m[0] + 2. * m[3] * vp + vr * vr * m[4] + m[7] * (vt * vt) + m[9] * (vp * vp);
                let (lr, lt, lp) = match frame {
                    VelocityFrame::Local => {
                        lnrf_frame_f32(vr, vt, vp, r as f32, a as f32, th as f32)
                    }
                    VelocityFrame::Raw => (vr, vt, vp),
                };
                cells.push([
                    field(0),
                    field(1),
                    lr,
                    lt,
                    lp,
                    field(5),
                    field(6),
                    field(7),
                    field(8),
                    1. / (-norm).sqrt(),
                ]);
            }
            Ok(Self { index, cells })
        };
        read().map_err(|e| format!("MB09 {path}: {e}"))
    }
}
impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "MB09";
    const DEFAULT_STEP: f32 = 2.;
    fn time(&self) -> Option<f64> {
        Some(2. * f64::from(self.index))
    }
    // All snapshots in this series use the same separately loaded grid.
    fn same_grid(&self, other: &Self) -> bool {
        self.cells.len() == other.cells.len()
    }
}

#[derive(Clone, Debug)]
pub struct Series {
    grid: Arc<Grid>,
    prefix: String,
    spin: f64,
    window: SnapshotWindow<Snapshot>,
}
impl Series {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let grid =
            Arc::new(Grid::read(&args.gfile).map_err(|e| format!("MB09 {}: {e}", args.gfile))?);
        let window = SnapshotWindow::load(args.indf, args.nt, |i| {
            Snapshot::read(&grid, &args.dfile, i, spin, VelocityFrame::Local)
        })?;
        Ok(Self {
            grid,
            prefix: args.dfile.clone(),
            spin,
            window,
        })
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window.advance(dt, |i| {
            Snapshot::read(&self.grid, &self.prefix, i, self.spin, VelocityFrame::Local)
        })
    }
    pub fn fluid_vars(&self, ray: &[FourVector], a: f32, f: &mut Fluid) {
        let start = self.window.reference_time(ray, a);
        for (i, point) in ray.iter().enumerate() {
            let snap = start.map_or(self.window.newest(), |t| {
                self.window.for_point(point, a, t, 0.)
            });
            let [_, r, th, ph] = point.data.map(|v| v as f32);
            let r64 = f64::from(r);
            let grid = &self.grid;
            let mut fields = [0., 1., 0., 1., 0., 1., 1., 1., 1., 1.];
            if r64 > grid.radii[0] && r64 <= *grid.radii.last().unwrap() {
                let axis_index = |axis: &[f64], x: f64| {
                    ((x - axis[0]) / (axis[axis.len() - 1] - axis[0]) * (axis.len() - 1) as f64)
                        .floor() as isize
                };
                let [xs, ys, zs] = &grid.axes;
                let x = if r64.ln() <= 25. {
                    r64.ln()
                } else {
                    zbrent(|x| r64.ln() - log_radius(x), 25., r64.ln(), 1e-6)
                };
                let y = zbrent(|y| f64::from(th) - theta(y, r64), 0., 1., 1e-6) as f32;
                let ph = (bl2ks_phi(r64, f64::from(ph), f64::from(a)) as f32)
                    .rem_euclid(std::f32::consts::TAU);
                let ix =
                    axis_index(xs, f64::from(x as f32)).clamp(0, xs.len() as isize - 2) as usize;
                let iy = axis_index(ys, f64::from(y));
                let lower = iy.clamp(0, ys.len() as isize - 1) as usize;
                let upper = (iy + 1).clamp(0, ys.len() as isize - 1) as usize;
                let iz = axis_index(zs, f64::from((f64::from(ph) / TAU) as f32));
                let z = iz.rem_euclid(zs.len() as isize) as usize;
                let dz = (TAU * (zs[1] - zs[0])) as f32;
                let min_phi = (zs[z] * TAU - if iz < 0 { TAU } else { 0. }) as f32;
                let wp = (ph - min_phi) / dz;
                let wt = if lower == upper {
                    0.
                } else {
                    ((f64::from(th) - theta(ys[lower], r64)).abs()
                        / f64::from((theta(ys[upper], r64) - theta(ys[lower], r64)) as f32))
                        as f32
                };
                let wr = if grid.radii[ix] <= f64::from(1. + (1. - a * a).sqrt()) {
                    1.
                } else {
                    ((r64 - grid.radii[ix]) / (grid.radii[ix + 1] - grid.radii[ix])) as f32
                };
                for (k, v) in fields.iter_mut().enumerate() {
                    let cell = |x: usize, y: usize, z: usize| {
                        snap.cells[(z * ys.len() + y) * xs.len() + x][k]
                    };
                    let plane = |z| {
                        let polar = |x| cell(x, lower, z) * (1. - wt) + cell(x, upper, z) * wt;
                        polar(ix) * (1. - wr) + polar(ix + 1) * wr
                    };
                    *v = plane(z) * (1. - wp) + plane((z + 1) % zs.len()) * wp;
                }
            }
            f.rho[i] = fields[0];
            f.p[i] = fields[1];
            let metric = blmetric_cov_f32(r, th, a);
            f.b[i] = FourVector::new(
                [fields[5], fields[6], fields[7], fields[8]].map(f64::from),
                metric,
            );
            f.bmag[i] = (f.b[i].norm_sq() as f32).max(0.).sqrt();
            let (vr, vt, vp) = lnrf_frame_inv_f32(fields[2], fields[3], fields[4], r, a, th);
            let ut = f64::from(fields[9]);
            f.u[i] = FourVector::new(
                [
                    ut,
                    ut * f64::from(vr),
                    ut * f64::from(vt),
                    ut * f64::from(vp),
                ],
                metric,
            );
        }
    }
}
/// Angle-integrated electromagnetic jet and wind power for each grid radius.
pub fn jet_wind_power(
    grid_path: &str,
    prefix: &str,
    index: i32,
    spin: f64,
) -> Result<(Vec<f64>, Vec<f64>), String> {
    let grid = Grid::read(grid_path).map_err(|e| format!("MB09 {grid_path}: {e}"))?;
    let snap = Snapshot::read(&grid, prefix, index, spin, VelocityFrame::Raw)?;
    let [xs, ys, zs] = &grid.axes;
    let (nx, ny, nz) = (xs.len(), ys.len(), zs.len());
    let mut jet = Vec::with_capacity(nx);
    let mut wind = Vec::with_capacity(nx);
    let ph: Vec<_> = ys.iter().flat_map(|_| zs.iter().map(|z| z * TAU)).collect();
    for (ix, &radius) in grid.radii.iter().enumerate() {
        let r = vec![radius; ny * nz];
        let mut angles = Vec::with_capacity(ny * nz);
        let mut jet_flux = Vec::with_capacity(ny * nz);
        let mut wind_flux = Vec::with_capacity(ny * nz);
        for (iy, &y) in ys.iter().enumerate() {
            let th = theta(y, radius);
            let metric = blmetric_cov(radius, th, spin);
            for iz in 0..nz {
                let c = snap.cells[(iz * ny + iy) * nx + ix].map(f64::from);
                let u = FourVector::new([c[9], c[2], c[3], c[4]], metric);
                let b = FourVector::new([c[5], c[6], c[7], c[8]], metric);
                let b2 = b.norm_sq();
                let flux = b2 * u.lower()[0] * u.data[1] - b.lower()[0] * b.data[1];
                let sigma = b2 / c[0];
                angles.push(th);
                jet_flux.push(if sigma > 1. { flux } else { 0. });
                wind_flux.push(if sigma < 1. && c[1] / (b2 / 8. / PI) < 2. {
                    flux
                } else {
                    0.
                });
            }
        }
        let integrate = |flux: &[f64]| {
            grtrans_core::kerr::surf_integral(flux, &r, &angles, &ph, spin, (1, ny, nz))[0]
        };
        jet.push(integrate(&jet_flux));
        wind.push(integrate(&wind_flux));
    }
    Ok((jet, wind))
}

pub fn convert(f: &Fluid, sp: &SourceParams) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let (n, mut b, mut t) = scale_sim_units(
        sp.mbh,
        sp.mdot,
        f64::from(0.0013_f32),
        &f.rho,
        &f.p,
        &f.bmag,
    );
    let low = 1. / sp.muval - 1.;
    for (i, ratio) in monika_e(&f.rho, &f.p, &f.bmag, low, sp.gminval * low)
        .into_iter()
        .enumerate()
    {
        if f.rho[i] == 0. {
            // Unit conversion divides by the simulation density. Treat the
            // exterior vacuum as zero field and temperature in physical units.
            b[i] = 0.;
            t[i] = 0.;
        } else {
            t[i] /= 1. + ratio;
        }
    }
    (n.clone(), n, b, t)
}
