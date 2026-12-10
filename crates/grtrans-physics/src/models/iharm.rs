//! The flat IHARM export read by fluid_model_iharm.f90 in c76cb11.
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use crate::fluid::{Fluid, FluidArgs};
use grtrans_core::constants::PI;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{
    bl2ks_phi, blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32, uks2ubl,
};
use grtrans_core::math::zbrent;
use std::fs::File;
use std::io::{BufReader, Read};

#[derive(Debug, Clone)]
struct Header {
    size: [usize; 3],
    spin: f32,
    slope: f64,
    gamma: f32,
    smooth: f32,
    xt: f32,
    power: f32,
    start: f64,
    mmks: bool,
    electrons: bool,
}
impl Header {
    fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let text = std::fs::read_to_string(&args.hfile)
            .map_err(|e| format!("IHARM {}: {e}", args.hfile))?;
        let h = text
            .split_whitespace()
            .map(|v| {
                v.replace(['D', 'd'], "e")
                    .parse::<f64>()
                    .map_err(|_| format!("invalid IHARM header value {v}"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if h.len() < 17
            || h[..17].iter().any(|v| !v.is_finite())
            || !(h[13] == 0.0 || h[13] == 1.0 && h.len() >= 19)
        {
            return Err(
                "IHARM requires a 17-value header, plus two unit scales for radiation dumps".into(),
            );
        }
        if (h[4] - spin).abs() > 1e-4 {
            return Err("IHARM snapshot spin differs from camera spin".into());
        }
        let mut size = [0; 3];
        for (dst, &val) in size.iter_mut().zip(&h[1..4]) {
            if !(val >= 2.0 && val <= i32::MAX as f64 && val.fract() == 0.0) {
                return Err("invalid IHARM grid dimensions".into());
            }
            *dst = val as usize;
        }
        if !matches!(h[11], 0.0 | 1.0) || !matches!(h[12], 0.0 | 1.0) {
            return Err("IHARM requires metric and electron flags of 0 or 1".into());
        }
        if h[11] == 1.0 && !(h[8] > 0.0 && h[9] >= 0.0 && h[9].fract() == 0.0) {
            return Err("invalid IHARM MMKS polar-map parameters".into());
        }
        Ok(Self {
            size,
            spin: h[4] as f32,
            slope: h[5],
            gamma: h[6] as f32,
            smooth: h[7] as f32,
            xt: h[8] as f32,
            power: h[9] as f32,
            start: h[10],
            mmks: h[11] == 1.0,
            electrons: h[12] == 1.0,
        })
    }
    fn theta(&self, x1: f64, x2: f64) -> f64 {
        if !self.mmks {
            return PI * x2 + (1.0 - self.slope) / 2.0 * (2.0 * PI * x2).sin();
        }
        // calcthmmks uses default REAL for theta_g, theta_j, D, and its inputs.
        let x = x2 as f32;
        let d =
            (PI / f64::from(2.0 + 2.0 / (self.xt.powf(self.power) * (1.0 + self.power)))) as f32;
        let geo =
            (PI * f64::from(x) + (1.0 - self.slope) / 2.0 * (2.0 * PI * f64::from(x)).sin()) as f32;
        let z = 2.0 * x - 1.0;
        let jet = (f64::from(d * z * (1.0 + (z / self.xt).powf(self.power) / (1.0 + self.power)))
            + PI / 2.0) as f32;
        f64::from(
            (f64::from(geo)
                + (-f64::from(self.smooth) * (f64::from(x1 as f32) - self.start)).exp()
                    * f64::from(jet - geo)) as f32,
        )
    }
    fn bl_vector(&self, vals: &[f32], x1: f32, x2: f32, r: f32) -> FourVector {
        let (x, y) = (f64::from(x1), f64::from(x2));
        let (dr, dth1, dth2) = if self.mmks {
            // The upstream finite-difference increments vanish at zero. Use
            // a finite centered increment on that coordinate.
            let dx = if x == 0.0 { 1e-4 } else { 1e-4 * x };
            let dy = if y == 0.0 { 1e-6 } else { 1e-6 * y };
            (
                x.exp(),
                f64::from(
                    (self.theta(x + dx / 2.0, y) as f32) - (self.theta(x - dx / 2.0, y) as f32),
                ) / dx,
                f64::from(
                    (self.theta(x, y + dy / 2.0) as f32) - (self.theta(x, y - dy / 2.0) as f32),
                ) / dy,
            )
        } else {
            (
                f64::from(r),
                0.0,
                f64::from((PI * (1.0 + (1.0 - self.slope) * (2.0 * PI * y).cos())) as f32),
            )
        };
        let vector = FourVector::flat([
            f64::from(vals[0]),
            dr * f64::from(vals[1]),
            dth1 * f64::from(vals[1]) + dth2 * f64::from(vals[2]),
            f64::from(vals[3]),
        ]);
        uks2ubl(&vector, f64::from(r), f64::from(self.spin))
    }
}

#[derive(Clone, Debug)]
struct Snapshot {
    index: i32,
    axes: [Vec<f32>; 3],
    // rho, internal energy, u^t, three LNRF velocities, four BL field components, kela.
    cells: Vec<[f32; 11]>,
}
impl Snapshot {
    fn read(args: &FluidArgs, h: &Header, index: i32) -> Result<Self, String> {
        let path = format!("{}{index:03}.bin", args.dfile);
        let file = File::open(&path).map_err(|e| format!("IHARM {path}: {e}"))?;
        let columns = 13 + usize::from(h.electrons);
        let count = h
            .size
            .into_iter()
            .try_fold(1usize, |p, s| p.checked_mul(s))
            .ok_or("IHARM grid size overflow")?;
        let bytes = count
            .checked_mul(columns * 4)
            .ok_or("IHARM file size overflow")?;
        if file.metadata().map_err(|e| e.to_string())?.len() != bytes as u64 {
            return Err(format!(
                "IHARM {path}: expected {bytes} bytes for {count} cells"
            ));
        }
        let mut reader = BufReader::new(file);
        let mut axes = h.size.map(|n| vec![f32::NAN; n]);
        let mut cells = Vec::with_capacity(count);
        let mut raw = [0u8; 56];
        for i in 0..h.size[0] {
            for j in 0..h.size[1] {
                for k in 0..h.size[2] {
                    reader
                        .read_exact(&mut raw[..4 * columns])
                        .map_err(|e| format!("IHARM {path}: {e}"))?;
                    let words = raw.as_chunks::<4>().0;
                    let vals: [f32; 14] = std::array::from_fn(|i| f32::from_le_bytes(words[i]));
                    for (axis, idx) in [i, j, k].into_iter().enumerate() {
                        let v = vals[axis];
                        let slot = &mut axes[axis][idx];
                        if !v.is_finite() || (!slot.is_nan() && *slot != v) {
                            return Err(format!("inconsistent IHARM axis {axis} in {path}"));
                        }
                        *slot = v;
                    }
                    let r = vals[0].exp();
                    let theta = h.theta(f64::from(vals[0]), f64::from(vals[1])) as f32;
                    let u = h.bl_vector(&vals[5..9], vals[0], vals[1], r).data;
                    let b = h.bl_vector(&vals[9..13], vals[0], vals[1], r).data;
                    let (vr, vt, vp) = lnrf_frame_f32(
                        (u[1] / u[0]) as f32,
                        (u[2] / u[0]) as f32,
                        (u[3] / u[0]) as f32,
                        r,
                        h.spin,
                        theta,
                    );
                    cells.push([
                        vals[3],
                        vals[4],
                        u[0] as f32,
                        vr,
                        vt,
                        vp,
                        b[0] as f32,
                        b[1] as f32,
                        b[2] as f32,
                        b[3] as f32,
                        vals[13],
                    ]);
                }
            }
        }
        if axes
            .iter()
            .any(|axis| axis.windows(2).any(|v| v[1] <= v[0]))
        {
            return Err(format!("IHARM axes must increase in {path}"));
        }
        Ok(Self { index, axes, cells })
    }
}
impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "IHARM";
    fn time(&self) -> Option<f64> {
        // The flat stream has no per-dump time. Use upstream's nominal spacing.
        Some(f64::from(self.index) * 20.0)
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.axes == other.axes
    }
}
#[derive(Clone, Debug)]
pub struct Series {
    header: Header,
    args: FluidArgs,
    window: SnapshotWindow<Snapshot>,
}
impl Series {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let header = Header::load(args, spin)?;
        let window =
            SnapshotWindow::load(args.indf, args.nt, |i| Snapshot::read(args, &header, i))?;
        Ok(Self {
            header,
            args: args.clone(),
            window,
        })
    }
    pub fn electrons(&self) -> bool {
        self.header.electrons
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window
            .advance(dt, |i| Snapshot::read(&self.args, &self.header, i))
    }
    pub fn fluid_vars(&self, x: &[FourVector], a: f32, f: &mut Fluid) {
        let start = self.window.reference_time(x, a);
        let h = &self.header;
        let [nx, ny, nz] = h.size;
        f.gamma = h.gamma;
        if h.electrons {
            f.kela.resize(x.len(), 0.0);
        }
        for (i, p) in x.iter().enumerate() {
            let s = start.map_or(self.window.newest(), |t| {
                self.window.for_point(p, a, t, 0.0)
            });
            let (r, theta) = (p.data[1] as f32, p.data[2] as f32);
            let x1 = r.ln();
            let map = |y| h.theta(f64::from(x1), y);
            let left = if h.mmks { -1.0 } else { 0.0 };
            // The cast of a near-pole angle to f32 can put the target just
            // outside the bracket. Use the corresponding boundary cell.
            let target = f64::from(theta);
            let x2 = if target <= map(left) {
                left
            } else if target >= map(1.0) {
                1.0
            } else {
                zbrent(|y| target - map(y), left, 1.0, 1e-6)
            } as f32;
            let phi = (bl2ks_phi(f64::from(r), f64::from(p.data[3] as f32), f64::from(a)) as f32)
                .rem_euclid(std::f32::consts::TAU);
            // iharm_vals fixes rd, td and pd to one; this selects the upper
            // corner in each dimension. The azimuthal dimension wraps.
            let lower = |q: f32, axis: &[f32]| {
                ((q - axis[0]) / (axis[axis.len() - 1] - axis[0]) * (axis.len() - 1) as f32).floor()
                    as isize
            };
            let ir = lower(x1, &s.axes[0]);
            let it = lower(x2, &s.axes[1]);
            let ip = lower(phi, &s.axes[2]);
            let upper =
                |idx: isize, n: usize| idx.saturating_add(1).clamp(0, n as isize - 1) as usize;
            let cell = s.cells[(upper(ir, nx) * ny + upper(it, ny)) * nz
                + (ip + 1).rem_euclid(nz as isize) as usize];
            let inside = x1 > s.axes[0][0];
            let taper = if s.axes[0][ir.clamp(0, nx as isize - 1) as usize].exp()
                <= 1.0 + (1.0 - a * a).sqrt()
            {
                0.001
            } else {
                1.0
            };
            f.rho[i] = if inside { cell[0] * taper } else { 0.0 };
            f.p[i] = if inside { cell[1] * taper } else { taper };
            if h.electrons {
                f.kela[i] = if inside { cell[10] * taper } else { taper };
            }
            let v = if inside {
                [cell[3], cell[4], cell[5]]
            } else {
                [0.; 3]
            };
            let u0 = if inside { f64::from(cell[2]) } else { 1.0 };
            let (vr, vt, vp) = lnrf_frame_inv_f32(v[0], v[1], v[2], r, a, theta);
            let metric = blmetric_cov_f32(r, theta, a);
            f.u[i].data = [
                u0,
                u0 * f64::from(vr),
                u0 * f64::from(vt),
                u0 * f64::from(vp),
            ];
            f.u[i].assign_metric(metric);
            f.b[i].data =
                std::array::from_fn(|q| if inside { f64::from(cell[q + 6]) } else { 1.0 });
            f.b[i].assign_metric(metric);
            f.bmag[i] = (f.b[i].dot(&f.b[i]) as f32).max(0.0).sqrt();
        }
    }
}
