//! KORAL formatted axisymmetric and three-dimensional simulation snapshots.
mod dump;
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use crate::fluid::{model, Fluid, FluidArgs, SourceParams};
pub use dump::{DumpCell, DumpLayout, RawDump};
use grtrans_core::constants::{K, MP, PI};
use grtrans_core::formatted::read_real_record;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32};
use std::fs::File;
use std::io::{BufRead, BufReader, Seek, SeekFrom};

/// Coordinate mapping and electron spectrum shared by all snapshots in a series.
#[derive(Clone, Debug, PartialEq)]
pub struct Grid {
    pub nphi: usize,
    pub nr: usize,
    pub nth: usize,
    pub spin: f32,
    /// Radial offset R0 in r = R0 + exp(x1).
    pub offset: f32,
    /// Polar mapping parameters h, aa, bb and pp in upstream order.
    pub h: f32,
    pub a: f32,
    pub b: f32,
    pub p: f32,
    pub bins: usize,
    /// Lower and upper Lorentz factors of the nonthermal electron bins.
    pub min: f32,
    pub max: f32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Geometry {
    Axisymmetric,
    Volume,
}

#[derive(Clone, Debug)]
pub struct Header {
    pub time: f64,
    pub grid: Grid,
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

impl Header {
    /// Read the native 2D or 3D formatted header and optional electron-bin record.
    /// The reader remains positioned at the first cell for an embedded dump header.
    pub fn read(
        reader: &mut impl BufRead,
        geometry: Geometry,
        binned: bool,
    ) -> Result<Self, String> {
        let volume = geometry == Geometry::Volume;
        let shift = usize::from(volume);
        let mut head = [0.; 11];
        read_real_record(reader, &mut head[..10 + shift], false)
            .map_err(|e| format!("KORAL header: {e}"))?;
        if head[..10 + shift].iter().any(|v| !v.is_finite()) {
            return Err("invalid KORAL header".into());
        }
        let size = |x: f64| {
            if x.fract() == 0.0 && (1.0..=i32::MAX as f64).contains(&x) {
                Ok(x as usize)
            } else {
                Err("invalid KORAL grid dimensions")
            }
        };
        let (bins, min, max) = if binned {
            let mut b = [0.; 3];
            read_real_record(reader, &mut b, false)
                .map_err(|e| format!("KORAL electron bin header: {e}"))?;
            if !(b[1] as f32 > 0.0 && b[2] as f32 > b[1] as f32 && (b[2] as f32).is_finite()) {
                return Err("invalid KORAL electron bin header".into());
            }
            (size(b[0])?, b[1] as f32, b[2] as f32)
        } else {
            (0, 1.0, 1.0)
        };
        let g = Grid {
            nphi: if volume { size(head[3])? } else { 1 },
            nr: size(head[1])?,
            nth: size(head[2])?,
            spin: head[3 + shift] as f32,
            offset: head[5 + shift] as f32,
            h: head[6 + shift] as f32,
            a: head[7 + shift] as f32,
            b: head[8 + shift] as f32,
            p: head[9 + shift] as f32,
            bins,
            min,
            max,
        };
        Ok(Self {
            grid: g,
            time: head[0],
        })
    }
}

impl Grid {
    /// Convert computational x2 to Boyer–Lindquist polar angle in radians
    /// at a positive physical radius (transformmksh32bl in both native modules).
    pub fn polar_angle(&self, x: f32, r: f32) -> f32 {
        let shape = self.a + 2.0_f32.powf(self.p) * (self.b - self.a) / r.powf(self.p);
        let phase = f64::from(self.h) * PI * f64::from(-0.5 + x + (1.0 - 2.0 * x) * shape);
        (0.5 * PI * (1.0 + phase.tan() / (0.5 * f64::from(self.h) * PI).tan())) as f32
    }
    /// Invert the header's polar map at a positive physical radius. A singular
    /// map can return a nonfinite value, as in the native transformbl2mksh3.
    pub fn polar_coordinate(&self, theta: f32, r: f32) -> f32 {
        let rp = r.powf(self.p);
        let phase =
            ((0.5 * f64::from(self.h) * PI).tan() * (1.0 - 2.0 * f64::from(theta) / PI)).atan();
        let radial_scale = f64::from(rp) / (f64::from(self.h) * PI);
        let denominator = (self.b - self.a) * 2.0_f32.powf(self.p) + (self.a - 0.5) * rp;
        (0.5 * (1.0 + radial_scale * (phase / f64::from(denominator)))) as f32
    }
}

#[derive(Clone, Debug)]
struct Snapshot {
    time: f64,
    grid: Grid,
    x1: Vec<f32>,
    x2: Vec<f32>,
    x3: Vec<f32>,
    // Density, electron temperature, BL u^t, three LNRF velocities, BL b^mu.
    cells: Vec<[f32; 10]>,
    be: Vec<f32>,
    electrons: Vec<f32>,
}

impl Snapshot {
    fn read(args: &FluidArgs, grid: &Grid, index: i32) -> Result<Self, String> {
        let volume = grid.nphi > 1;
        let digits = if volume { 4 } else { 3 };
        let path = format!("{}{index:0digits$}", args.dfile);
        let file = File::open(&path).map_err(|e| format!("{path}: {e}"))?;
        let mut reader = BufReader::new(file);
        let geometry = if volume {
            Geometry::Volume
        } else {
            Geometry::Axisymmetric
        };
        let Header {
            grid: dump_grid,
            time,
        } = Header::read(&mut reader, geometry, grid.bins > 0)?;
        if &dump_grid != grid {
            return Err(format!("incompatible KORAL header in {path}"));
        }
        let empty = || Self {
            time,
            grid: dump_grid.clone(),
            x1: vec![],
            x2: vec![],
            x3: vec![],
            be: vec![],
            cells: vec![],
            electrons: vec![],
        };
        let scale_b = args.scalefac.sqrt();
        let start = reader.stream_position().map_err(|e| e.to_string())?;
        let mut s = empty();
        let regular = read_cell_lines(&mut reader, grid, &path, |layout, plane, i, j, row| {
            s.store_cell(layout, [plane, i, j], row, args.scalefac, scale_b, &path)
        });
        if let Err(line_error) = regular {
            // Wrapped or packed records do not advertise their 3D layout. Only
            // the fallback scans the dump to distinguish its two native widths.
            let rewind =
                |r: &mut BufReader<File>| r.seek(SeekFrom::Start(start)).map_err(|e| e.to_string());
            rewind(&mut reader)?;
            let layout = record_layout(&mut reader, grid).ok_or(line_error)?;
            rewind(&mut reader)?;
            s = empty();
            dump::visit_columns(&mut reader, grid, layout, |plane, i, j, row| {
                s.store_cell(layout, [plane, i, j], row, args.scalefac, scale_b, &path)
            })?;
        }
        if ![&s.x1, &s.x2, &s.x3].iter().all(|axis| {
            axis.windows(2)
                .all(|v| v[0].is_finite() && v[1].is_finite() && v[1] > v[0])
        }) {
            return Err(format!("KORAL axes must increase in {path}"));
        }
        if volume {
            let dx = 2.0 * PI / grid.nphi as f64;
            if s.x3
                .windows(2)
                .any(|v| (f64::from(v[1] - v[0]) - dx).abs() > 1e-4 * dx)
            {
                return Err(format!(
                    "KORAL azimuths must span one uniform periodic grid in {path}"
                ));
            }
        }
        Ok(s)
    }
    fn store_cell(
        &mut self,
        layout: DumpLayout,
        [plane, i, j]: [usize; 3],
        v: &[f64],
        scale: f64,
        scale_b: f64,
        path: &str,
    ) -> Result<(), String> {
        let cell = layout.cell(v);
        let (x1, x2) = (cell.x1, cell.x2);
        if j == 0 && plane == 0 {
            self.x1.push(x1);
        }
        if i == 0 && plane == 0 {
            self.x2.push(x2);
        }
        if x1 != self.x1[i] || x2 != self.x2[j] {
            return Err(format!("non-rectangular KORAL grid in {path}"));
        }
        if let Some([x3, _]) = cell.azimuth {
            if i == 0 && j == 0 {
                self.x3.push(x3);
            }
            if self.x3[plane] != x3 {
                return Err(format!("non-rectangular KORAL azimuths in {path}"));
            }
            self.be.push(cell.be.unwrap() as f32);
        }
        let [ut, ur, uth, uphi] = cell.velocity;
        let (vr, vt, vp) = lnrf_frame_f32(
            (ur / ut) as f32,
            (uth / ut) as f32,
            (uphi / ut) as f32,
            cell.radius,
            self.grid.spin,
            cell.theta,
        );
        self.cells.push([
            (cell.density * scale) as f32,
            cell.electron_temperature as f32,
            ut as f32,
            vr,
            vt,
            vp,
            (cell.magnetic_field[0] * scale_b) as f32,
            (cell.magnetic_field[1] * scale_b) as f32,
            (cell.magnetic_field[2] * scale_b) as f32,
            (cell.magnetic_field[3] * scale_b) as f32,
        ]);
        if self.grid.bins > 0 {
            self.electrons
                .extend(v[42..].iter().map(|n| (n * scale) as f32));
        }
        Ok(())
    }
}

fn read_cell_lines(
    reader: &mut impl BufRead,
    grid: &Grid,
    path: &str,
    mut visit: impl FnMut(DumpLayout, usize, usize, usize, &[f64]) -> Result<(), String>,
) -> Result<(), String> {
    let volume = grid.nphi > 1;
    let mut lines = reader.lines();
    let first = numbers(&next_line(&mut lines)?)?;
    // The two volume layouts share a header. Use the first cell to
    // choose the layout, then enforce that width throughout the dump.
    let layout = if volume && grid.bins > 0 {
        DumpLayout::VolumeLong
    } else if volume {
        match first.len() {
            23 => DumpLayout::VolumeShort,
            38 => DumpLayout::VolumeLong,
            n => {
                return Err(format!(
                    "{path}: expected 23 or 38 columns in a KORAL3D cell, got {n}"
                ))
            }
        }
    } else {
        DumpLayout::Axisymmetric
    };
    let columns = layout.width(grid.bins)?;
    let mut rows = std::iter::once(Ok(first))
        .chain(lines.map(|line| numbers(&line.map_err(|e| e.to_string())?)));
    for plane in 0..grid.nphi {
        for i in 0..grid.nr {
            for j in 0..grid.nth {
                let v = rows.next().ok_or("unexpected end of KORAL file")??;
                if v.len() != columns {
                    return Err(format!(
                        "{path} cell ({i},{j}): expected {columns} columns, got {}",
                        v.len()
                    ));
                }
                visit(layout, plane, i, j, &v)?;
            }
        }
    }
    Ok(())
}

fn record_layout(reader: &mut impl BufRead, grid: &Grid) -> Option<DumpLayout> {
    let cells = grid.nr.checked_mul(grid.nth)?.checked_mul(grid.nphi)?;
    let mut count = 0usize;
    for line in reader.lines() {
        let line = line.ok()?;
        let fields = line.split(['!', '/']).next()?;
        for word in fields
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|w| !w.is_empty())
        {
            let repeat = match word.split_once('*') {
                Some((n, _)) => n.parse().ok()?,
                None => 1,
            };
            count = count.checked_add(repeat)?;
        }
    }
    let candidates = if grid.nphi > 1 {
        &[DumpLayout::VolumeShort, DumpLayout::VolumeLong][..]
    } else {
        &[DumpLayout::Axisymmetric][..]
    };
    candidates.iter().copied().find(|layout| {
        layout
            .width(grid.bins)
            .ok()
            .and_then(|w| w.checked_mul(cells))
            == Some(count)
    })
}

impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "KORAL";
    fn time(&self) -> Option<f64> {
        Some(self.time)
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.grid == other.grid && self.x1 == other.x1 && self.x2 == other.x2 && self.x3 == other.x3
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
        Self::load_grid(args, spin, binned, false)
    }
    pub fn load_volume(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        Self::load_grid(args, spin, false, true)
    }
    /// The standalone KORAL3D initializer with doingnth enabled.
    pub(crate) fn load_binned_volume(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        Self::load_grid(args, spin, true, true)
    }
    fn load_grid(args: &FluidArgs, spin: f64, binned: bool, volume: bool) -> Result<Self, String> {
        let file = File::open(&args.hfile).map_err(|e| format!("{}: {e}", args.hfile))?;
        let geometry = if volume {
            Geometry::Volume
        } else {
            Geometry::Axisymmetric
        };
        let grid = Header::read(&mut BufReader::new(file), geometry, binned)?.grid;
        if grid.nr < 2 || grid.nth < 4 || volume && grid.nphi < 2 {
            return Err("invalid KORAL camera grid dimensions".into());
        }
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
            let x2 = g.polar_coordinate(th, r);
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
            let thl = g.polar_angle(s.x2[j], rl);
            let width = if j == k {
                g.polar_angle(s.x2[0], rl)
            } else {
                g.polar_angle(s.x2[k], rl) - thl
            };
            let td = ((th - thl) / width).abs();
            let indices = [l * g.nth + j, l * g.nth + k, u * g.nth + j, u * g.nth + k];
            let bilinear = |v: [f32; 4]| {
                (1.0 - rd) * ((1.0 - td) * v[0] + td * v[1]) + rd * ((1.0 - td) * v[2] + td * v[3])
            };
            let volume = g.nphi > 1;
            let (plane, next, pd) = if volume {
                let azimuth = f64::from(point.data[3] as f32);
                let offset = (azimuth - f64::from(s.x3[0])).rem_euclid(2.0 * PI);
                let coord = offset / (2.0 * PI) * g.nphi as f64;
                let plane = coord.floor() as usize % g.nphi;
                (plane, (plane + 1) % g.nphi, coord.fract() as f32)
            } else {
                (0, 0, 0.0)
            };
            let stride = g.nr * g.nth;
            let interpolate = |field: &dyn Fn(usize) -> f32| {
                let low = bilinear(indices.map(|idx| field(idx + plane * stride)));
                if volume {
                    (1.0 - pd) * low + pd * bilinear(indices.map(|idx| field(idx + next * stride)))
                } else {
                    low
                }
            };
            let value = |column: usize| interpolate(&|idx| s.cells[idx][column]);
            let pole = if volume { 1 } else { 3 };
            let inside = x1 > s.x1[0] && x2 > s.x2[pole];
            // Upstream masks electron bins only on the lower polar boundary.
            if inside {
                for bin in 0..g.bins {
                    // KORAL3D sets the third interpolation weight to zero for bins,
                    // selecting the lower azimuth plane throughout the cell.
                    f.nnth[i * g.bins + bin] = bilinear(
                        indices.map(|index| s.electrons[(index + plane * stride) * g.bins + bin]),
                    );
                }
            }
            let region = match f.model {
                model::KORAL3D_DISK => th > 0.25 && f64::from(th) < PI - 0.25,
                model::KORAL3D_TOPJET => th > 0.0 && f64::from(th) < PI / 2.0,
                model::KORAL3D_BOTJET => f64::from(th) > PI / 2.0 && f64::from(th) < PI,
                _ => true,
            };
            let polar_trusted = x2 > s.x2[pole] && x2 < s.x2[g.nth - 1 - pole] && region;
            let trusted = x1 > s.x1[0] && polar_trusted;
            let taper = if volume && (l == 0 || rl <= 1.0 + (1.0 - a * a).sqrt()) {
                0.001
            } else {
                1.0
            };
            if volume {
                f.be[i] = if trusted {
                    interpolate(&|idx| s.be[idx])
                } else {
                    0.0
                };
            }
            f.rho[i] = if trusted { value(0) * taper } else { 0.0 };
            f.p[i] = if trusted {
                value(1) * taper
            } else if polar_trusted {
                // The radial temperature floor is applied before the innermost-zone taper.
                taper
            } else {
                1.0
            };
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
        let sigma = b * b / (rho * 8.988e20 * 4.0 * PI);
        let cut = sigma >= sp.sigcut;
        let te = if sp.gminval >= 1.0 && !f.be.is_empty() {
            let beta2 = (2.0 * f64::from(f.rho[i]) * K * f64::from(f.p[i] + f.be[i])
                / MP
                / f64::from(f.bmag[i] * f.bmag[i]))
            .powi(2);
            let ratio = if f.bmag[i] > 0.0 {
                sp.gminval * beta2 / (1.0 + beta2) + 1.0 / (1.0 + beta2)
            } else {
                sp.gminval
            };
            f64::from(2.0 * f.p[i] + f.be[i]) / (2.0 + ratio)
        } else {
            f64::from(f.p[i])
        };
        // The jet branch reads an unassigned sigmacgs in c76cb11. Use
        // the magnetization already computed for andrew_sigcut above.
        let excluded = match f.model {
            model::KORAL3D_DISK => f.be[i] >= 0.05,
            model::KORAL3D_TOPJET | model::KORAL3D_BOTJET => f.be[i] <= 0.05 && sigma <= 1.0,
            _ => false,
        };
        density.push(if cut { 0.0 } else { rho / MP });
        field.push(if excluded { 0.0 } else { b });
        temp.push(if excluded {
            10.0
        } else if cut {
            1e9
        } else {
            te
        });
    }
    (density, vec![0.0; f.npts], field, temp)
}
