//! HARMPI full and small dumps from fluid_model_harmpi.f90.
mod bl3;
use super::{
    harm_grid,
    snapshot_window::{SnapshotWindow, TimedSnapshot},
};
use crate::fluid::{Fluid, FluidArgs};
use bl3::Bl3;
use grtrans_core::{
    four_vector::{FourVector, Metric},
    kerr::{bl2ks_phi, lnrf_frame_f32, uks2ubl},
    math::zbrent,
};
use std::{
    f64::consts::PI,
    fs::File,
    io::{BufRead, BufReader, Read},
    sync::Arc,
};

#[derive(Clone, Debug)]
struct Header {
    bl3: Option<Bl3>,
    dims: [usize; 3],
    spin: f32,
    slope: f64,
    gamma: f64,
    heated: bool,
    small: bool,
    columns: usize,
    velocity: usize,
}
fn open(path: &str) -> Result<BufReader<File>, String> {
    File::open(path)
        .map(BufReader::new)
        .map_err(|e| format!("HARMPI {path}: {e}"))
}
fn read_line(input: &mut BufReader<File>, path: &str) -> Result<String, String> {
    let mut line = String::new();
    // The source reads at most 200 header numbers. Bound a missing newline.
    input
        .take(65536)
        .read_line(&mut line)
        .map_err(|e| format!("HARMPI {path}: {e}"))?;
    if line.len() == 65536 {
        return Err(format!("HARMPI {path}: header too long"));
    }
    Ok(line)
}
impl Header {
    fn read(path: &str, spin: f64) -> Result<Self, String> {
        let line = read_line(&mut open(path)?, path)?;
        let h: Vec<f64> = line
            .split_whitespace()
            .map(|s| {
                s.replace(['d', 'D'], "e")
                    .parse()
                    .map_err(|_| format!("HARMPI {path}: invalid header number"))
            })
            .collect::<Result<_, _>>()?;
        if h.len() < 37 || !h.iter().all(|v| v.is_finite()) {
            return Err("HARMPI requires a valid simulation header".into());
        }
        let dims: [usize; 3] = std::array::from_fn(|i| h[4 + i] as usize);
        if (0..3).any(|i| dims[i] < 2 || dims[i] as f64 != h[4 + i]) {
            return Err("invalid HARMPI grid dimensions".into());
        }
        if (h[18] - spin).abs() > 1e-4 {
            return Err("HARMPI snapshot spin differs from camera spin".into());
        }
        let at = |i: usize, default: f64| h.get(i).copied().unwrap_or(default);
        let legacy = h.len() == 46;
        let bl = if legacy { h[44] } else { at(60, 1.) };
        let bl3 = if bl == 3. {
            Some(Bl3::from_header(&h)?)
        } else {
            None
        };
        let heated = !legacy && (at(39, 0.) == 1. || at(40, 0.) == 1.);
        let small = !legacy && at(67, 0.) == 1.;
        let npr = at(37, 8.);
        let columns = if small {
            npr + if heated { 3. } else { 0. }
        } else if heated {
            39. + npr
        } else {
            42.
        };
        let velocity = 18. + at(38, -1.);
        if !(8. ..=4096.).contains(&columns)
            || columns.fract() != 0.
            || velocity < 0.
            || velocity.fract() != 0.
            || (!small && velocity + 12. > columns)
            || (small && heated && columns < 14.)
        {
            return Err("invalid HARMPI column layout".into());
        }
        Ok(Self {
            bl3,
            dims,
            spin: h[18] as f32,
            slope: h[35],
            gamma: h[19],
            heated,
            small,
            columns: columns as usize,
            velocity: velocity as usize,
        })
    }
    fn count(&self) -> Result<usize, String> {
        self.dims
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or_else(|| "HARMPI grid too large".into())
    }
    fn theta(&self, x2: f64) -> f64 {
        PI / 2. * (1. + x2) + (1. - self.slope) * 0.5 * (PI * (1. + x2)).sin()
    }
    fn derivatives(&self, xyz: &[f32; 6], geometry: Option<&Geometry>) -> [f64; 3] {
        if let Some(bl3) = &self.bl3 {
            return geometry.map_or_else(
                || bl3.derivatives(f64::from(xyz[0]), f64::from(xyz[1])),
                |g| g.derivatives,
            );
        }
        // c76cb11 passes x1_arr as the radial multiplier to umksh2uks.
        let dt = (PI / 2. * (1. + (1. - self.slope) * (PI * f64::from(1. + xyz[1])).cos())) as f32;
        [f64::from(xyz[0]), 0., f64::from(dt)]
    }
    fn vector(&self, v: [f64; 4], xyz: &[f32; 6], derivatives: [f64; 3]) -> [f64; 4] {
        let [dr, tx, ty] = derivatives;
        let ks = FourVector::flat([v[0], dr * v[1], tx * v[1] + ty * v[2], v[3]]);
        uks2ubl(&ks, f64::from(xyz[3]), f64::from(self.spin)).data
    }
}
/// The ASCII header is followed by little-endian floats with columns varying fastest.
fn rows(
    path: &str,
    count: usize,
    cols: usize,
    mut consume: impl FnMut(usize, &[f32]) -> Result<(), String>,
) -> Result<(), String> {
    let mut input = open(path)?;
    let header = read_line(&mut input, path)?;
    let bytes = count
        .checked_mul(cols)
        .and_then(|v| v.checked_mul(4))
        .and_then(|v| v.checked_add(header.len()))
        .ok_or("HARMPI size overflow")?;
    if input.get_ref().metadata().map_err(|e| e.to_string())?.len() != bytes as u64 {
        return Err(format!("HARMPI {path}: expected {bytes} bytes"));
    }
    let mut raw = vec![0; cols * 4];
    let mut row = vec![0.; cols];
    for i in 0..count {
        input
            .read_exact(&mut raw)
            .map_err(|e| format!("HARMPI {path}: {e}"))?;
        for (value, &w) in row.iter_mut().zip(raw.as_chunks::<4>().0) {
            *value = f32::from_le_bytes(w);
        }
        consume(i, &row)?;
    }
    Ok(())
}

#[derive(Clone, Debug)]
struct Geometry {
    coordinates: [f32; 6],
    cov: Metric,
    inverse_time: [f64; 4],
    derivatives: [f64; 3],
}
fn geometry(path: &str, count: usize) -> Result<Vec<Geometry>, String> {
    let mut grid = Vec::new();
    rows(path, count, 58, |_, w| {
        grid.push(Geometry {
            derivatives: [47, 51, 52].map(|i| f64::from(w[i])),
            coordinates: w[3..9].try_into().unwrap(),
            cov: Metric([9, 10, 11, 12, 14, 15, 16, 19, 20, 24].map(|i| f64::from(w[i]))),
            inverse_time: std::array::from_fn(|i| f64::from(w[i + 25])),
        });
        Ok(())
    })?;
    Ok(grid)
}

impl Geometry {
    fn vectors(&self, w: &[f32]) -> ([f64; 4], [f64; 4]) {
        let m = self.cov;
        let mut u = FourVector::new([0., w[2].into(), w[3].into(), w[4].into()], m);
        let mut b = FourVector::new([0., w[5].into(), w[6].into(), w[7].into()], m);
        let alpha = 1. / (-self.inverse_time[0]).sqrt();
        let gamma = (1. + u.norm_sq().max(0.)).sqrt();
        u.data[0] = gamma / alpha;
        for q in 1..4 {
            u.data[q] -= gamma * self.inverse_time[q] * alpha;
        }
        b.data[0] = u.dot(&b);
        for q in 1..4 {
            b.data[q] = (b.data[q] + b.data[0] * u.data[q]) / u.data[0];
        }
        (u.data, b.data)
    }
}

#[derive(Clone, Debug)]
struct Snapshot {
    index: i32,
    axes: [Vec<f32>; 3],
    cells: Vec<[f32; 14]>,
}
impl Snapshot {
    fn read(
        h: &Header,
        prefix: &str,
        index: i32,
        grid: Option<&[Geometry]>,
    ) -> Result<Self, String> {
        let path = format!("{prefix}{index:03}");
        let [_, ny, nz] = h.dims;
        let mut axes: [Vec<f32>; 3] = Default::default();
        let mut cells = Vec::new();
        rows(&path, h.count()?, h.columns, |i, w| {
            let (xyz, density, energy, entropy, u, b) = if let Some(grid) = grid {
                let g = &grid[i];
                let (u, b) = g.vectors(w);
                (g.coordinates, w[0], w[1], 10, u, b)
            } else {
                let v = h.velocity;
                (
                    w[3..9].try_into().unwrap(),
                    w[9],
                    w[10],
                    17,
                    std::array::from_fn(|q| f64::from(w[v + q])),
                    std::array::from_fn(|q| f64::from(w[v + 8 + q])),
                )
            };
            for (axis, ix) in [i / nz / ny, i / nz % ny, i % nz].into_iter().enumerate() {
                if !xyz[axis].is_finite() {
                    return Err(format!("invalid HARMPI axis {axis} in {path}"));
                }
                if ix == axes[axis].len() {
                    axes[axis].push(xyz[axis]);
                } else if axes[axis][ix] != xyz[axis] {
                    return Err(format!("inconsistent HARMPI axis {axis} in {path}"));
                }
            }
            let derivatives = h.derivatives(&xyz, grid.map(|g| &g[i]));
            let u = h.vector(u, &xyz, derivatives);
            let b = h.vector(b, &xyz, derivatives);
            let (vr, vt, vp) = lnrf_frame_f32(
                (u[1] / u[0]) as f32,
                (u[2] / u[0]) as f32,
                (u[3] / u[0]) as f32,
                xyz[3],
                h.spin,
                xyz[4],
            );
            let mut cell = [0.; 14];
            cell[..10].copy_from_slice(&[
                density,
                (f64::from(energy.max(0.)) * (h.gamma - 1.)) as f32,
                u[0] as f32,
                vr,
                vt,
                vp,
                b[0] as f32,
                b[1] as f32,
                b[2] as f32,
                b[3] as f32,
            ]);
            if h.heated {
                cell[10..].copy_from_slice(&w[entropy..entropy + 4]);
            }
            cells.push(cell);
            Ok(())
        })?;
        if axes.iter().any(|v| v.windows(2).any(|p| p[0] >= p[1])) {
            return Err(format!("HARMPI axes must increase in {path}"));
        }
        Ok(Self { index, axes, cells })
    }
}
impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "HARMPI";
    const DEFAULT_STEP: f32 = 1.;
    fn time(&self) -> Option<f64> {
        Some(f64::from(self.index))
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.axes == other.axes
    }
}
#[derive(Clone, Debug)]
pub struct Series {
    h: Header,
    prefix: String,
    grid: Option<Arc<[Geometry]>>,
    window: SnapshotWindow<Snapshot>,
}
impl Series {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let h = Header::read(&args.hfile, spin)?;
        let grid = if h.small {
            Some(Arc::from(geometry(&args.gfile, h.count()?)?))
        } else {
            None
        };
        let window = SnapshotWindow::load(args.indf, args.nt, |i| {
            Snapshot::read(&h, &args.dfile, i, grid.as_deref())
        })?;
        Ok(Self {
            h,
            prefix: args.dfile.clone(),
            window,
            grid,
        })
    }
    pub fn electrons(&self) -> bool {
        self.h.heated
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window.advance(dt, |i| {
            Snapshot::read(&self.h, &self.prefix, i, self.grid.as_deref())
        })
    }
    pub fn fluid_vars(&self, ray: &[FourVector], a: f32, f: &mut Fluid) {
        let start = self.window.reference_time(ray, a);
        if self.h.heated {
            f.kela.resize(ray.len(), 0.);
            for field in &mut f.kel_extra {
                field.resize(ray.len(), 0.);
            }
        }
        for (i, p) in ray.iter().enumerate() {
            let s = start.map_or(self.window.newest(), |t| self.window.for_point(p, a, t, 0.));
            let [_, r, theta, ph] = p.data.map(|v| v as f32);
            let target = f64::from(theta).clamp(0., PI);
            let (x1, x2) = if let Some(bl3) = &self.h.bl3 {
                let r = f64::from(r);
                (
                    bl3.radial_coordinate(r) as f32,
                    zbrent(|y| target - bl3.theta(y, r), -1., 1., 1e-6) as f32,
                )
            } else {
                (
                    r.ln(),
                    zbrent(|y| target - self.h.theta(y), -1., 1., 1e-6) as f32,
                )
            };
            let phi = (bl2ks_phi(f64::from(r), f64::from(ph), f64::from(a)) as f32)
                .rem_euclid(std::f32::consts::TAU);
            let corner = harm_grid::upper_corner(&s.axes, [x1, x2, phi], a);
            let cell = &s.cells[corner.index];
            harm_grid::assign(f, i, cell, &corner, r, theta, a);
            if self.h.heated {
                for (q, field) in std::iter::once(&mut f.kela)
                    .chain(f.kel_extra.iter_mut())
                    .enumerate()
                {
                    field[i] = if corner.inside {
                        cell[10 + q] * corner.taper
                    } else {
                        corner.taper
                    };
                }
            }
        }
    }
}
