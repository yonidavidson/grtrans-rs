//! The flat IHARM export read by fluid_model_iharm.f90 in c76cb11.
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use super::ByteOrder;
use crate::fluid::{Fluid, FluidArgs};
use grtrans_core::constants::PI;
use grtrans_core::formatted::read_real_prefix;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{bl2ks_phi, blmetric_cov_f32, lnrf_frame_f32, uks2ubl};
use grtrans_core::math::zbrent;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};

/// The original 17-field flat-export header, with two unit scales when radiation is enabled.
#[derive(Debug, Clone)]
pub struct Header {
    pub time: f64,
    pub size: [usize; 3],
    pub spin: f32,
    pub slope: f64,
    pub gamma: f64,
    pub smooth: f64,
    pub xt: f64,
    pub power: f64,
    pub start: f64,
    pub mmks: bool,
    pub electrons: bool,
    pub primitive_count: i32,
    pub radius_bounds: [f64; 2],
    /// Length and mass scales in that order, for radiation exports.
    pub radiation_units: Option<[f64; 2]>,
}

/// Scratch arrays from the standalone IHARM grid interface. Each packed tensor
/// has its native component order. Dropping the workspace releases all four arrays.
#[derive(Debug)]
pub struct GridWorkspace {
    pub determinant: Vec<f32>,
    pub metric_cov: Vec<[f32; 10]>,
    pub metric_con: Vec<[f32; 10]>,
    pub drdx: Vec<[f32; 16]>,
}

impl GridWorkspace {
    /// Fortran uses the argument NX for determinants and the module's N for tensors.
    pub fn new(
        determinants: usize,
        tensors: usize,
    ) -> Result<Self, std::collections::TryReserveError> {
        fn zeros<T: Default + Clone>(
            count: usize,
        ) -> Result<Vec<T>, std::collections::TryReserveError> {
            let mut values = Vec::new();
            values.try_reserve_exact(count)?;
            values.resize(count, T::default());
            Ok(values)
        }
        Ok(Self {
            determinant: zeros(determinants)?,
            metric_cov: zeros(tensors)?,
            metric_con: zeros(tensors)?,
            drdx: zeros(tensors)?,
        })
    }
}

/// One point in the standalone IHARM grid. Azimuth varies fastest.
#[derive(Clone, Copy, Debug)]
pub struct GridPoint {
    pub coordinates: [f32; 3],
    pub radius: f32,
    pub theta: f32,
    pub phi: f32,
}

/// One cell from the standalone IHARM flat export. The four-vectors carry
/// the local Boyer–Lindquist metric assigned by read_iharm_data_file.
#[derive(Clone, Copy, Debug)]
pub struct SnapshotCell {
    pub grid: GridPoint,
    pub density: f32,
    pub internal_energy: f32,
    pub velocity: FourVector,
    pub magnetic: FourVector,
    pub electron_entropy: Option<f32>,
}

/// One element of the legacy array overload of findx2iharm. The array
/// uses a single slope (the first row's) and the shifted [-1, 1] convention.
pub fn shifted_polar_residual(x2: f64, theta: f64, slope: f64) -> f64 {
    let angle = PI * (1.0 + x2);
    theta - (PI / 2.0 * (1.0 + x2) + (1.0 - slope) / 2.0 * angle.sin())
}

impl Header {
    pub fn read(reader: &mut impl BufRead) -> Result<Self, String> {
        let mut h = [f64::NAN; 200];
        let fields = read_real_prefix(reader, &mut h).map_err(|e| format!("IHARM header: {e}"))?;
        if fields < 17
            || h[..17].iter().any(|v| !v.is_finite())
            || !matches!(h[13], 0.0 | 1.0)
            || h[13] == 1.0 && (fields < 19 || h[17..19].iter().any(|v| !v.is_finite()))
        {
            return Err(
                "IHARM requires a 17-value header, plus two unit scales for radiation dumps".into(),
            );
        }
        let mut size = [0; 3];
        for (dst, &val) in size.iter_mut().zip(&h[1..4]) {
            if !(val >= 1.0 && val <= i32::MAX as f64 && val.fract() == 0.0) {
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
            time: h[0],
            size,
            spin: h[4] as f32,
            slope: h[5],
            gamma: h[6],
            smooth: h[7],
            xt: h[8],
            power: h[9],
            start: h[10],
            mmks: h[11] == 1.,
            electrons: h[12] == 1.,
            primitive_count: h[14] as i32,
            radius_bounds: [h[15], h[16]],
            radiation_units: (h[13] == 1.).then(|| [h[17], h[18]]),
        })
    }

    /// Generate the coordinates of read_iharm_grid_file. The header supplies
    /// startx1. Its caller must supply the two angular starts and all spacings.
    /// Indices start at one in the coordinate formulas.
    pub fn uniform_grid(
        &self,
        angular_starts: [f64; 2],
        spacing: [f64; 3],
    ) -> Result<Vec<GridPoint>, String> {
        if angular_starts
            .iter()
            .chain(&spacing)
            .any(|v| !v.is_finite())
        {
            return Err("invalid IHARM grid starts or spacing".into());
        }
        let count = self
            .size
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or("IHARM grid size overflow")?;
        let mut cells = Vec::new();
        cells
            .try_reserve_exact(count)
            .map_err(|e| format!("IHARM grid: {e}"))?;
        for i in 1..=self.size[0] {
            let x1 = (self.start + spacing[0] * i as f64) as f32;
            let radius = x1.exp();
            for j in 1..=self.size[1] {
                let x2 = (angular_starts[0] + spacing[1] * j as f64) as f32;
                let theta = self.theta(f64::from(x1), f64::from(x2)) as f32;
                for k in 1..=self.size[2] {
                    let x3 = (angular_starts[1] + spacing[2] * k as f64) as f32;
                    let phi = (f64::from(2. * x3) * PI) as f32;
                    cells.push(GridPoint {
                        coordinates: [x1, x2, x3],
                        radius,
                        theta,
                        phi,
                    });
                }
            }
        }
        Ok(cells)
    }

    /// Polar angle at grid coordinates, using the metric selected by the header.
    pub fn theta(&self, x1: f64, x2: f64) -> f64 {
        if !self.mmks {
            return PI * x2 + (1.0 - self.slope) / 2.0 * (2.0 * PI * x2).sin();
        }
        self.mmks_theta(x1, x2)
    }

    fn mmks_theta(&self, x1: f64, x2: f64) -> f64 {
        // calcthmmks uses default REAL for theta_g, theta_j, D, and its inputs.
        let x = x2 as f32;
        let (xt, power) = (self.xt as f32, self.power as f32);
        let d = (PI / f64::from(2.0 + 2.0 / (xt.powf(power) * (1.0 + power)))) as f32;
        let geo =
            (PI * f64::from(x) + (1.0 - self.slope) / 2.0 * (2.0 * PI * f64::from(x)).sin()) as f32;
        let z = 2.0 * x - 1.0;
        let jet =
            (f64::from(d * z * (1.0 + (z / xt).powf(power) / (1.0 + power))) + PI / 2.0) as f32;
        f64::from(
            (f64::from(geo)
                + (-f64::from(self.smooth as f32) * (f64::from(x1 as f32) - self.start)).exp()
                    * f64::from(jet - geo)) as f32,
        )
    }
    /// Residual used by findx2mksh or findx2mmks for the active metric.
    pub fn polar_residual(&self, x1: f64, x2: f64, theta: f64) -> f64 {
        theta - self.theta(x1, x2)
    }

    /// Map radius, polar angle and azimuth into the header's grid coordinates.
    /// Angles beyond the representable bracket use the nearest boundary.
    pub fn grid_coordinates(&self, r: f32, theta: f32, phi: f32) -> [f32; 3] {
        let x1 = r.ln();
        let left = if self.mmks { -1.0 } else { 0.0 };
        let residual = |y| self.polar_residual(f64::from(x1), y, f64::from(theta));
        let x2 = if residual(left) <= 0.0 {
            left
        } else if residual(1.0) >= 0.0 {
            1.0
        } else {
            zbrent(residual, left, 1.0, 1e-6)
        };
        [x1, x2 as f32, phi]
    }

    /// Transform MKS four-vector components into Kerr–Schild components.
    pub fn mks_vector_to_ks(&self, v: [f64; 4], r: f32, x2: f32) -> [f64; 4] {
        let derivative =
            (PI * (1.0 + (1.0 - self.slope) * (2.0 * PI * f64::from(x2)).cos())) as f32;
        [
            v[0],
            f64::from(r) * v[1],
            f64::from(derivative) * v[2],
            v[3],
        ]
    }

    /// Transform MMKS four-vector components into Kerr–Schild components.
    /// The original centered differences become 0/0 on a zero grid coordinate.
    /// At zero, use the nominal increment for that axis.
    pub fn mmks_vector_to_ks(&self, v: [f64; 4], x1: f64, x2: f64) -> [f64; 4] {
        let dx = if x1 == 0.0 { 1e-4 } else { 1e-4 * x1 };
        let dy = if x2 == 0.0 { 1e-6 } else { 1e-6 * x2 };
        let dth1 = f64::from(
            self.mmks_theta(x1 + dx / 2.0, x2) as f32 - self.mmks_theta(x1 - dx / 2.0, x2) as f32,
        ) / dx;
        let dth2 = f64::from(
            self.mmks_theta(x1, x2 + dy / 2.0) as f32 - self.mmks_theta(x1, x2 - dy / 2.0) as f32,
        ) / dy;
        [v[0], x1.exp() * v[1], dth1 * v[1] + dth2 * v[2], v[3]]
    }

    /// Read a raw IHARM stream in file order. The exporter writes azimuth
    /// fastest. Each cell supplies its own coordinates. Like Fortran, the
    /// standalone reader consumes only the prefix selected by the header.
    pub fn read_snapshot(&self, bytes: &[u8], order: ByteOrder) -> io::Result<Vec<SnapshotCell>> {
        let stride = self.cell_bytes();
        let length = self
            .size
            .into_iter()
            .try_fold(stride, usize::checked_mul)
            .ok_or_else(|| io::Error::other("IHARM snapshot size overflow"))?;
        let data = bytes
            .get(..length)
            .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated IHARM cells"))?;
        Ok(data
            .chunks_exact(stride)
            .map(|raw| self.decode_cell(raw, order))
            .collect())
    }

    fn cell_bytes(&self) -> usize {
        4 * (13 + usize::from(self.electrons))
    }

    fn decode_cell(&self, raw: &[u8], order: ByteOrder) -> SnapshotCell {
        let words = raw.as_chunks::<4>().0;
        let field = |i: usize| order.float32(words[i]);
        let [x1, x2, x3] = std::array::from_fn(field);
        let radius = x1.exp();
        let theta = self.theta(f64::from(x1), f64::from(x2)) as f32;
        let metric = blmetric_cov_f32(radius, theta, self.spin);
        let vector = |start: usize| {
            let v = std::array::from_fn(|i| f64::from(field(start + i)));
            let mut bl = self.bl_vector(v, x1, x2, radius);
            bl.metric = metric;
            bl
        };
        SnapshotCell {
            grid: GridPoint {
                coordinates: [x1, x2, x3],
                radius,
                theta,
                phi: x3,
            },
            density: field(3),
            internal_energy: field(4),
            velocity: vector(5),
            magnetic: vector(9),
            electron_entropy: self.electrons.then(|| field(13)),
        }
    }

    fn bl_vector(&self, v: [f64; 4], x1: f32, x2: f32, r: f32) -> FourVector {
        let ks = if self.mmks {
            self.mmks_vector_to_ks(v, f64::from(x1), f64::from(x2))
        } else {
            self.mks_vector_to_ks(v, r, x2)
        };
        uks2ubl(&FourVector::flat(ks), f64::from(r), f64::from(self.spin))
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
        let stride = h.cell_bytes();
        let count = h
            .size
            .into_iter()
            .try_fold(1usize, |p, s| p.checked_mul(s))
            .ok_or("IHARM grid size overflow")?;
        let bytes = count
            .checked_mul(stride)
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
                        .read_exact(&mut raw[..stride])
                        .map_err(|e| format!("IHARM {path}: {e}"))?;
                    let cell = h.decode_cell(&raw[..stride], ByteOrder::Little);
                    for (axis, idx) in [i, j, k].into_iter().enumerate() {
                        let v = cell.grid.coordinates[axis];
                        let slot = &mut axes[axis][idx];
                        if !v.is_finite() || (!slot.is_nan() && *slot != v) {
                            return Err(format!("inconsistent IHARM axis {axis} in {path}"));
                        }
                        *slot = v;
                    }
                    let r = cell.grid.radius;
                    let theta = cell.grid.theta;
                    let u = cell.velocity.data;
                    let b = cell.magnetic.data;
                    let (vr, vt, vp) = lnrf_frame_f32(
                        (u[1] / u[0]) as f32,
                        (u[2] / u[0]) as f32,
                        (u[3] / u[0]) as f32,
                        r,
                        h.spin,
                        theta,
                    );
                    cells.push([
                        cell.density,
                        cell.internal_energy,
                        u[0] as f32,
                        vr,
                        vt,
                        vp,
                        b[0] as f32,
                        b[1] as f32,
                        b[2] as f32,
                        b[3] as f32,
                        cell.electron_entropy.unwrap_or(0.),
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
    const DOUBLE_TIME_OFFSET: bool = true;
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
        let file = File::open(&args.hfile).map_err(|e| format!("IHARM {}: {e}", args.hfile))?;
        let header = Header::read(&mut BufReader::new(file))?;
        if (f64::from(header.spin) - spin).abs() > 1e-4 {
            return Err("IHARM snapshot spin differs from camera spin".into());
        }
        if header.size.iter().any(|&n| n < 2) {
            return Err("the IHARM camera requires at least two points per axis".into());
        }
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
        f.gamma = h.gamma as f32;
        if h.electrons {
            f.kela.resize(x.len(), 0.0);
        }
        for (i, p) in x.iter().enumerate() {
            let s = start.map_or(self.window.newest(), |t| {
                self.window.for_point(p, a, t, 0.0)
            });
            let (r, theta) = (p.data[1] as f32, p.data[2] as f32);
            let phi = (bl2ks_phi(f64::from(r), f64::from(p.data[3] as f32), f64::from(a)) as f32)
                .rem_euclid(std::f32::consts::TAU);
            let grid = h.grid_coordinates(r, theta, phi);
            let corner = super::harm_grid::upper_corner(&s.axes, grid, a);
            let cell = &s.cells[corner.index];
            super::harm_grid::assign(f, i, cell, &corner, r, theta, a);
            if h.electrons {
                f.kela[i] = if corner.inside {
                    cell[10] * corner.taper
                } else {
                    corner.taper
                };
            }
        }
    }
}
