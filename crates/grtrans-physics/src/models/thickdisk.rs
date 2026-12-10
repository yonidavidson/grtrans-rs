//! McKinney THICKDISK field-line dumps and simulation grids.
pub mod diagnostics;
use super::{
    mckinney_grid::{Grid, Map},
    snapshot_window::{SnapshotWindow, TimedSnapshot},
};
use crate::fluid::{Fluid, FluidArgs, SourceParams};
use grtrans_core::{
    four_vector::FourVector,
    kerr::{blmetric_cov, ksmetric_cov, lnrf_frame_f32, uks2ubl},
};
use std::{
    borrow::Cow,
    f64::consts::{PI, TAU},
    fs,
    sync::Arc,
};

/// Modified polar coordinate (upstream calcthmks6_8).
pub(super) fn theta(y: f64, r: f64) -> f64 {
    let slope = f64::from(0.3_f32) + r / 20.;
    let outer = 0.5 * PI * (1. + (slope * (y - 0.5)).atan() / (slope * 0.5).atan());
    let h = 2.
        - f64::from(1.3_f32)
            * (r / f64::from(2.8_f32)).powf(-(0.5 + (r / 15. - 40. / 15.).atan() / PI));
    let inner = PI * y + 0.5 * (1. - h) * (TAU * y).sin();
    let switch = ((r - 40.) / 20.).atan() / PI;
    let blended = inner * (0.5 - switch) + outer * (0.5 + switch);
    let angle = 2. * y - 1.;
    let weight = f64::from(0.15_f32);
    let mid = PI * 0.5 * (weight * angle + (1. - weight) * angle.powi(5) + 1.);
    mid + (0.5 + ((r - 5.) / 2.).atan() / PI) * (blended - mid)
}
#[derive(Debug)]
struct Header {
    dims: [usize; 3],
    time: f64,
    gamma: f32,
    spin: f64,
    rout: f32,
    columns: usize,
}
impl Header {
    fn parse(data: &[u8]) -> Result<(Self, &[u8]), String> {
        let end = data
            .iter()
            .take(65536)
            .position(|&b| b == b'\n')
            .ok_or("missing THICKDISK header newline")?;
        let text = std::str::from_utf8(&data[..end]).map_err(|_| "invalid THICKDISK header")?;
        let words = text
            .split_whitespace()
            .map(|w| {
                w.replace(['D', 'd'], "e")
                    .parse()
                    .map_err(|_| "invalid THICKDISK number")
            })
            .collect::<Result<Vec<f64>, _>>()?;
        if words.len() != 30 || !words.iter().all(|x| x.is_finite()) {
            return Err("THICKDISK expects a 30-value header".into());
        }
        let dims: [usize; 3] = std::array::from_fn(|i| words[1 + i] as usize);
        if dims
            .iter()
            .enumerate()
            .any(|(i, &n)| n < 2 || n as f64 != words[1 + i])
            || words[29] < 1.
            || words[29] > u32::MAX as f64
            || words[29].fract() != 0.
        {
            return Err("invalid THICKDISK dimensions or column count".into());
        }
        Ok((
            Self {
                time: words[0],
                dims,
                gamma: words[11] as f32,
                spin: words[12],
                rout: words[15] as f32,
                columns: words[29] as usize,
            },
            &data[end + 1..],
        ))
    }
    fn count(&self) -> Result<usize, String> {
        self.dims
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or_else(|| "THICKDISK cell count overflow".into())
    }
    /// Return the original binary slice, or decode a list-directed ASCII table
    /// to the same on-disk scalar precision before the coordinate transforms.
    fn body<'a, const W: usize>(
        &self,
        body: &'a [u8],
        decode: impl Fn(&str) -> Result<[u8; W], std::num::ParseFloatError>,
    ) -> Result<Cow<'a, [u8]>, String> {
        let size = self
            .count()?
            .checked_mul(self.columns)
            .and_then(|n| n.checked_mul(W))
            .ok_or("THICKDISK byte count overflow")?;
        let is_text = body.iter().any(|b| b.is_ascii_whitespace() || *b == b',')
            && body
                .iter()
                .all(|b| b.is_ascii_graphic() || b.is_ascii_whitespace());
        if !is_text {
            return if size == body.len() {
                Ok(Cow::Borrowed(body))
            } else {
                Err(format!(
                    "THICKDISK expected {size} bytes, found {}",
                    body.len()
                ))
            };
        }
        let text = std::str::from_utf8(body).expect("ASCII body");
        let words = text
            .split(|c: char| c.is_ascii_whitespace() || c == ',')
            .filter(|s| !s.is_empty());
        let mut bytes = Vec::new();
        for word in words {
            let (repeat, value) = match word.split_once('*') {
                Some((copies, value)) => (
                    copies
                        .parse::<usize>()
                        .map_err(|_| "invalid THICKDISK repeat count")?,
                    value,
                ),
                None => (1, word),
            };
            if repeat == 0 || repeat > (size - bytes.len()) / W {
                return Err("THICKDISK formatted table exceeds its declared dimensions or has an invalid repeat count".into());
            }
            let value = if value.contains(['d', 'D']) {
                Cow::Owned(value.replace(['d', 'D'], "e"))
            } else {
                Cow::Borrowed(value)
            };
            let v = decode(&value).map_err(|_| "invalid THICKDISK formatted number")?;
            bytes
                .try_reserve(repeat * W)
                .map_err(|_| "THICKDISK formatted table too large")?;
            for _ in 0..repeat {
                bytes.extend_from_slice(&v);
            }
        }
        if bytes.len() != size {
            return Err(format!(
                "THICKDISK expected {} formatted values, found {}",
                size / W,
                bytes.len() / W
            ));
        }
        Ok(Cow::Owned(bytes))
    }
    fn map(&self) -> Map {
        Map::Thickdisk(f64::from(if self.rout > 1000. {
            500_f32.ln()
        } else {
            1e5_f32.ln()
        }))
    }
}
fn file(path: &str) -> Result<Vec<u8>, String> {
    fs::read(path).map_err(|e| format!("THICKDISK {path}: {e}"))
}
fn path(prefix: &str, index: i32) -> String {
    format!("{prefix}{index:04}.bin")
}

#[derive(Debug)]
struct Geometry {
    grid: Grid,
    physical: Vec<[f64; 2]>,
    map: Map,
}
impl Geometry {
    fn read(path: &str, h: &Header) -> Result<Self, String> {
        let map = h.map();
        let data = file(path)?;
        if data.starts_with(&12u32.to_le_bytes()) || data.starts_with(&12u32.to_be_bytes()) {
            let grid =
                Grid::from_records(&data, map).map_err(|e| format!("THICKDISK {path}: {e}"))?;
            if grid.axes.each_ref().map(|v| v.len()) != h.dims {
                return Err("THICKDISK grid dimensions differ from dump".into());
            }
            return Ok(Self {
                grid,
                physical: Vec::new(),
                map,
            });
        }
        let (g, body) = Header::parse(&data)?;
        if g.dims != h.dims || (h.spin - g.spin).abs() > 1e-4 || g.columns < 53 {
            return Err("incompatible THICKDISK geometry header".into());
        }
        let body = g.body(body, |word| word.parse().map(f64::to_le_bytes))?;
        let [nx, ny, _] = g.dims;
        let mut axes: [Vec<f64>; 3] = Default::default();
        let mut physical = Vec::with_capacity(g.count()?);
        for (i, row) in body.as_chunks::<8>().0.chunks_exact(g.columns).enumerate() {
            let v = |j: usize| f64::from_le_bytes(row[j]);
            for (q, j) in [i % nx, i / nx % ny, i / nx / ny].into_iter().enumerate() {
                if j == axes[q].len() {
                    axes[q].push(v(3 + q));
                } else if axes[q][j] != v(3 + q) {
                    return Err(format!("inconsistent THICKDISK grid axis {q}"));
                }
            }
            physical.push([v(6), v(8)]);
        }
        let grid = Grid::from_axes(axes, g.count()?, map).map_err(|e| e.to_string())?;
        Ok(Self {
            grid,
            physical,
            map,
        })
    }
    fn point(&self, i: usize) -> (f64, f64, f64, f64, f64) {
        let [xs, ys, zs] = &self.grid.axes;
        let x = xs[i % xs.len()];
        let y = ys[i / xs.len() % ys.len()];
        let radius = self.grid.radii[i % xs.len()];
        let [physical, phi] = self
            .physical
            .get(i)
            .copied()
            .unwrap_or_else(|| [radius, TAU * zs[i / xs.len() / ys.len()]]);
        (x, y, physical, theta(y, radius), phi)
    }
    fn jacobian(&self, x: f64, y: f64) -> [f64; 3] {
        let r = self.map.radius(x);
        let dx = if x == 0. { 1e-4 } else { 1e-4 * x };
        let dr = 1e-4 * r;
        let dy = if y == 0. { 1e-6 } else { 1e-6 * y };
        let drdx = (self.map.radius(x + 0.5 * dx) - self.map.radius(x - 0.5 * dx)) / dx;
        [
            drdx,
            drdx * (theta(y, r + 0.5 * dr) - theta(y, r - 0.5 * dr)) / dr,
            (theta(y + 0.5 * dy, r) - theta(y - 0.5 * dy, r)) / dy,
        ]
    }
}

#[derive(Clone, Debug)]
struct Snapshot {
    cells: Vec<[f32; 10]>,
    time: f64,
}
impl Snapshot {
    fn decode(
        data: &[u8],
        geo: &Geometry,
        spin: f64,
        jonfix: bool,
        local: bool,
    ) -> Result<Self, String> {
        let (h, body) = Header::parse(data)?;
        if h.dims != geo.grid.axes.each_ref().map(|v| v.len())
            || (h.spin - spin).abs() > 1e-4
            || h.columns < 11
        {
            return Err("incompatible THICKDISK field-line header".into());
        }
        if h.map() != geo.map {
            return Err("inconsistent THICKDISK coordinates".into());
        }
        let body = h.body(body, |word| word.parse().map(f32::to_le_bytes))?;
        let mut cells = Vec::with_capacity(h.count()?);
        for (i, row) in body.as_chunks::<4>().0.chunks_exact(h.columns).enumerate() {
            let v = |j: usize| f64::from(f32::from_le_bytes(row[j]));
            let (x, y, r, th, ph) = geo.point(i);
            let radius = geo.map.radius(x);
            let [dr, tx, ty] = geo.jacobian(x, y);
            let ks = ksmetric_cov(r, th, ph, spin);
            let transform =
                |t, vr, vt, vp| FourVector::new([t, dr * vr, tx * vr + ty * vt, TAU * vp], ks);
            let tu = v(4);
            let uks = transform(tu, tu * v(5), tu * v(6), tu * v(7));
            let mut bks = transform(0., v(8), v(9), v(10));
            let b0 = bks.dot(&uks);
            bks.data[0] = b0;
            for q in 1..4 {
                bks.data[q] = (bks.data[q] + b0 * uks.data[q]) / tu;
            }
            let u = uks2ubl(&uks, radius, spin);
            let mut b = uks2ubl(&bks, radius, spin);
            b.assign_metric(blmetric_cov(r, th, spin));
            let mut rho = v(0);
            let mut pressure = f64::from(h.gamma - 1.) * v(1);
            if jonfix && b.norm_sq() / rho >= 10. + 20. * ((9. - radius) / 9.).clamp(0., 1.) {
                rho = f64::from(1e-18_f32);
                pressure = rho;
            }
            let (vr, vt, vp) = if local {
                lnrf_frame_f32(
                    (u.data[1] / u.data[0]) as f32,
                    (u.data[2] / u.data[0]) as f32,
                    (u.data[3] / u.data[0]) as f32,
                    r as f32,
                    spin as f32,
                    th as f32,
                )
            } else {
                (u.data[1] as f32, u.data[2] as f32, u.data[3] as f32)
            };
            cells.push([
                rho as f32,
                pressure as f32,
                vr,
                vt,
                vp,
                b.data[0] as f32,
                b.data[1] as f32,
                b.data[2] as f32,
                b.data[3] as f32,
                u.data[0] as f32,
            ]);
        }
        Ok(Self {
            time: h.time,
            cells,
        })
    }
}
impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "THICKDISK";
    const DEFAULT_STEP: f32 = 2.;
    fn time(&self) -> Option<f64> {
        Some(self.time)
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.cells.len() == other.cells.len()
    }
}
#[derive(Clone, Debug)]
pub struct Series {
    geo: Arc<Geometry>,
    args: FluidArgs,
    spin: f64,
    window: SnapshotWindow<Snapshot>,
}
impl Series {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let first = file(&path(&args.dfile, args.indf))?;
        let (h, _) = Header::parse(&first)?;
        let geo = Arc::new(Geometry::read(&args.gfile, &h)?);
        let window = SnapshotWindow::load(args.indf, args.nt, |i| {
            if i == args.indf {
                Snapshot::decode(&first, &geo, spin, args.jonfix == 1, true)
            } else {
                Snapshot::decode(
                    &file(&path(&args.dfile, i))?,
                    &geo,
                    spin,
                    args.jonfix == 1,
                    true,
                )
            }
        })?;
        Ok(Self {
            geo,
            args: args.clone(),
            spin,
            window,
        })
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window.advance(dt, |i| {
            Snapshot::decode(
                &file(&path(&self.args.dfile, i))?,
                &self.geo,
                self.spin,
                self.args.jonfix == 1,
                true,
            )
        })
    }
    pub fn fluid_vars(&self, ray: &[FourVector], a: f32, f: &mut Fluid) {
        let start = self.window.reference_time(ray, a);
        for (i, p) in ray.iter().enumerate() {
            let snapshot =
                start.map_or(self.window.newest(), |t| self.window.for_point(p, a, t, 0.));
            self.geo.grid.assign(&snapshot.cells, p, a, f, i);
        }
    }
}
pub fn convert(f: &Fluid, sp: &SourceParams) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let (n, mut nth, b, t) = super::mb09::convert(f, sp);
    for (i, v) in nth.iter_mut().enumerate() {
        *v = if f.rho[i] > 0. && f64::from(f.bmag[i]).powi(2) / f64::from(f.rho[i]) > 1. {
            sp.jetalphaval * b[i].powi(2) / (8. * PI * sp.gminval) * (sp.p1 - 2.)
                / (sp.p1 - 1.)
                / 8.2e-7
        } else {
            0.
        };
    }
    (n, nth, b, t)
}
