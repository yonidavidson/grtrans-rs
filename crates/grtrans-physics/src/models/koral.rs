//! Axisymmetric KORAL and KORALNTH formatted snapshots (fluid_model_koral.f90).
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use crate::fluid::{Fluid, FluidArgs, SourceParams};
use grtrans_core::constants::{MP, PI};
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32};
use std::fs::File;
use std::io::{BufRead, BufReader};

#[derive(Clone, Debug, PartialEq)]
struct Grid {
    nr: usize,
    nth: usize,
    spin: f32,
    offset: f32,
    h: f32,
    a: f32,
    b: f32,
    p: f32,
    bins: usize,
    min: f32,
    max: f32,
}

fn numbers(line: &str) -> Result<Vec<f64>, String> {
    line.split_whitespace()
        .map(|s| {
            s.replace(['D', 'd'], "e")
                .parse()
                .map_err(|_| format!("invalid KORAL number {s:?}"))
        })
        .collect()
}

fn next_line(lines: &mut impl Iterator<Item = std::io::Result<String>>) -> Result<String, String> {
    lines
        .next()
        .ok_or("unexpected end of KORAL file")?
        .map_err(|e| e.to_string())
}

fn header(
    lines: &mut impl Iterator<Item = std::io::Result<String>>,
    binned: bool,
) -> Result<(Grid, f64), String> {
    let head = numbers(&next_line(lines)?)?;
    if head.len() < 10 || head[..10].iter().any(|v| !v.is_finite()) {
        return Err("invalid KORAL header".into());
    }
    let size = |x: f64, min| {
        if x.fract() == 0.0 && x >= min && x <= i32::MAX as f64 {
            Ok(x as usize)
        } else {
            Err("invalid KORAL grid dimensions")
        }
    };
    let (bins, min, max) = if binned {
        let b = numbers(&next_line(lines)?)?;
        if b.len() != 3
            || !(b[1] as f32 > 0.0 && b[2] as f32 > b[1] as f32 && (b[2] as f32).is_finite())
        {
            return Err("invalid KORAL electron bin header".into());
        }
        (size(b[0], 1.0)?, b[1] as f32, b[2] as f32)
    } else {
        (0, 1.0, 1.0)
    };
    let g = Grid {
        nr: size(head[1], 2.0)?,
        nth: size(head[2], 4.0)?,
        spin: head[3] as f32,
        offset: head[5] as f32,
        h: head[6] as f32,
        a: head[7] as f32,
        b: head[8] as f32,
        p: head[9] as f32,
        bins,
        min,
        max,
    };
    Ok((g, head[0]))
}

impl Grid {
    fn theta(&self, x: f32, r: f32) -> f32 {
        let shape = self.a + 2.0_f32.powf(self.p) * (self.b - self.a) / r.powf(self.p);
        let phase = f64::from(self.h) * PI * f64::from(-0.5 + x + (1.0 - 2.0 * x) * shape);
        (0.5 * PI * (1.0 + phase.tan() / (0.5 * f64::from(self.h) * PI).tan())) as f32
    }
    fn polar(&self, theta: f32, r: f32) -> f32 {
        let rp = r.powf(self.p);
        let phase =
            ((0.5 * f64::from(self.h) * PI).tan() * (1.0 - 2.0 * f64::from(theta) / PI)).atan();
        (0.5 * (1.0
            + f64::from(rp) / (f64::from(self.h) * PI) * phase
                / f64::from((self.b - self.a) * 2.0_f32.powf(self.p) + (self.a - 0.5) * rp)))
            as f32
    }
}

#[derive(Clone, Debug)]
struct Snapshot {
    time: f64,
    grid: Grid,
    x1: Vec<f32>,
    x2: Vec<f32>,
    // Density, electron temperature, BL u^t, three LNRF velocities, BL b^mu.
    cells: Vec<[f32; 10]>,
    electrons: Vec<f32>,
}

impl Snapshot {
    fn read(args: &FluidArgs, grid: &Grid, index: i32) -> Result<Self, String> {
        let path = format!("{}{:03}", args.dfile, index);
        let file = File::open(&path).map_err(|e| format!("{path}: {e}"))?;
        let mut lines = BufReader::new(file).lines();
        let (dump_grid, time) = header(&mut lines, grid.bins > 0)?;
        if &dump_grid != grid {
            return Err(format!("incompatible KORAL header in {path}"));
        }
        let mut s = Self {
            time,
            grid: dump_grid,
            x1: vec![],
            x2: vec![],
            cells: vec![],
            electrons: vec![],
        };
        let scale_b = args.scalefac.sqrt();
        for i in 0..grid.nr {
            for j in 0..grid.nth {
                let v = numbers(&next_line(&mut lines)?)?;
                let columns = if grid.bins > 0 { 42 + grid.bins } else { 38 };
                if v.len() != columns {
                    return Err(format!(
                        "{path} cell ({i},{j}): expected {columns} columns, got {}",
                        v.len()
                    ));
                }
                let (x1, x2) = (v[3] as f32, v[4] as f32);
                if j == 0 {
                    s.x1.push(x1);
                }
                if i == 0 {
                    s.x2.push(x2);
                }
                if x1 != s.x1[i] || x2 != s.x2[j] {
                    return Err(format!("non-rectangular KORAL grid in {path}"));
                }
                let (vr, vt, vp) = lnrf_frame_f32(
                    (v[12] / v[11]) as f32,
                    (v[13] / v[11]) as f32,
                    (v[14] / v[11]) as f32,
                    v[5] as f32,
                    grid.spin,
                    v[6] as f32,
                );
                s.cells.push([
                    (v[9] * args.scalefac) as f32,
                    v[32] as f32,
                    v[11] as f32,
                    vr,
                    vt,
                    vp,
                    (v[24] * scale_b) as f32,
                    (v[25] * scale_b) as f32,
                    (v[26] * scale_b) as f32,
                    (v[27] * scale_b) as f32,
                ]);
                if grid.bins > 0 {
                    s.electrons
                        .extend(v[42..].iter().map(|n| (n * args.scalefac) as f32));
                }
            }
        }
        if ![&s.x1, &s.x2].iter().all(|axis| {
            axis.windows(2)
                .all(|v| v[0].is_finite() && v[1].is_finite() && v[1] > v[0])
        }) {
            return Err(format!("KORAL axes must increase in {path}"));
        }
        Ok(s)
    }
}

impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "KORAL";
    fn time(&self) -> Option<f64> {
        Some(self.time)
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.grid == other.grid && self.x1 == other.x1 && self.x2 == other.x2
    }
}

#[derive(Clone, Debug)]
pub struct Series {
    window: SnapshotWindow<Snapshot>,
    args: FluidArgs,
    grid: Grid,
}

impl Series {
    pub fn load(args: &FluidArgs, spin: f64, binned: bool) -> Result<Self, String> {
        let file = File::open(&args.hfile).map_err(|e| format!("{}: {e}", args.hfile))?;
        let (grid, _) = header(&mut BufReader::new(file).lines(), binned)?;
        if (f64::from(grid.spin) - spin).abs() > 1e-4 {
            return Err("KORAL header spin does not match camera spin".into());
        }
        if !args.scalefac.is_finite() || args.scalefac < 0.0 {
            return Err("KORAL fscalefac must be finite and nonnegative".into());
        }
        let window = SnapshotWindow::load(args.indf, args.nt, |i| Snapshot::read(args, &grid, i))?;
        Ok(Self {
            args: args.clone(),
            grid,
            window,
        })
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window
            .advance(dt, |i| Snapshot::read(&self.args, &self.grid, i))
    }
    pub fn fluid_vars(&self, ray: &[FourVector], a: f32, f: &mut Fluid) {
        let g = &self.grid;
        let start = self.window.reference_time(ray, a);
        let newest = self.window.newest();
        f.nrelbin = g.bins;
        f.bingammamin = g.min;
        f.bingammamax = g.max;
        f.nnth = vec![0.0; ray.len() * g.bins];
        let bracket = |axis: &[f32], x: f32| {
            let end = axis.len() - 1;
            let k = ((x - axis[0]) / (axis[end] - axis[0]) * end as f32).floor() as isize;
            (
                k.clamp(0, end as isize) as usize,
                k.saturating_add(1).clamp(0, end as isize) as usize,
            )
        };
        for (i, point) in ray.iter().enumerate() {
            let s = start.map_or(newest, |t| self.window.for_point(point, a, t, 1e-8));
            let (r, th) = (point.data[1] as f32, point.data[2] as f32);
            let x1 = (f64::from(r) - f64::from(g.offset)).ln() as f32;
            let x2 = g.polar(th, r);
            let (l, u) = bracket(&s.x1, x1);
            let (j, k) = bracket(&s.x2, x2);
            let rl = g.offset + s.x1[l].exp();
            let ru = g.offset + s.x1[u].exp();
            let rd = if l == u {
                0.0
            } else if l == 0 || rl <= 1.0 + (1.0 - a * a).sqrt() {
                1.0
            } else {
                (r - rl) / (ru - rl)
            };
            let thl = g.theta(s.x2[j], rl);
            let width = if j == k {
                g.theta(s.x2[0], rl)
            } else {
                g.theta(s.x2[k], rl) - thl
            };
            let td = ((th - thl) / width).abs();
            let indices = [l * g.nth + j, l * g.nth + k, u * g.nth + j, u * g.nth + k];
            let bilinear = |v: [f32; 4]| {
                (1.0 - rd) * ((1.0 - td) * v[0] + td * v[1]) + rd * ((1.0 - td) * v[2] + td * v[3])
            };
            let value = |column: usize| bilinear(indices.map(|index| s.cells[index][column]));
            let inside = x1 > s.x1[0] && x2 > s.x2[3];
            // Upstream masks electron bins only on the lower polar boundary.
            if inside {
                for bin in 0..g.bins {
                    f.nnth[i * g.bins + bin] =
                        bilinear(indices.map(|index| s.electrons[index * g.bins + bin]));
                }
            }
            let trusted = inside && x2 < s.x2[g.nth - 4];
            f.rho[i] = if trusted { value(0) } else { 0.0 };
            f.p[i] = if trusted { value(1) } else { 1.0 };
            let ut = if trusted { f64::from(value(2)) } else { 1.0 };
            let [vr, vt, vp] = if trusted {
                [value(3), value(4), value(5)]
            } else {
                [0.0, 1.0, 0.0]
            };
            let (ur, uth, uph) = lnrf_frame_inv_f32(vr, vt, vp, r, a, th);
            let metric = blmetric_cov_f32(r, th, a);
            f.u[i].data = [
                ut,
                ut * f64::from(ur),
                ut * f64::from(uth),
                ut * f64::from(uph),
            ];
            f.u[i].assign_metric(metric);
            f.b[i].data = std::array::from_fn(|c| {
                if trusted {
                    f64::from(value(6 + c))
                } else {
                    1.0
                }
            });
            f.b[i].assign_metric(metric);
            f.bmag[i] = (f.b[i].dot(&f.b[i]) as f32).max(0.0).sqrt();
        }
    }
}

pub fn convert(f: &Fluid, sp: &SourceParams) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mut density = Vec::with_capacity(f.npts);
    let mut field = Vec::with_capacity(f.npts);
    let mut temp = Vec::with_capacity(f.npts);
    for i in 0..f.npts {
        let rho = f64::from(f.rho[i]) * sp.nfac;
        let b = f64::from(f.bmag[i]) * (4.0 * PI).sqrt() * sp.nfac.sqrt();
        let cut = b * b / (rho * 8.988e20 * 4.0 * PI) >= sp.sigcut;
        density.push(if cut { 0.0 } else { rho / MP });
        field.push(b);
        temp.push(if cut { 1e9 } else { f64::from(f.p[i]) });
    }
    (density, vec![0.0; f.npts], field, temp)
}
