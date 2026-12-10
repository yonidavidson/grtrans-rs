//! HARM3D snapshot reader for the Chris White binary layout in c76cb11.
use super::records::{invalid, Records};
use super::snapshot_window::{SnapshotWindow, TimedSnapshot};
use crate::fluid::{Fluid, FluidArgs, SourceParams};
use crate::models::{harm::scale_sim_units, powerlaw::monika_e};
use grtrans_core::constants::{C, G, MP, MSUN, PI};
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{
    bl2ks_phi, blmetric_cov_f32, lnrf_frame_f32, lnrf_frame_inv_f32, uks2ubl,
};
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek};

/// Values assigned by the original `read_harm3d_data_header(nhead)`.
#[derive(Debug, PartialEq)]
pub struct GridHeader {
    pub dimensions: [usize; 3],
    pub start: [f32; 3],
    pub spacing: [f32; 3],
    pub spin: f32,
    pub gamma: f32,
    pub h: f32,
    pub time: f64,
}

impl GridHeader {
    /// Pass 15 for the Chris White layout. Longer headers put spin and gamma in columns 13–14.
    pub fn read(reader: &mut impl BufRead, columns: usize) -> io::Result<Self> {
        if columns < 14 {
            return Err(invalid("HARM3D header needs at least 14 fields"));
        }
        let mut values = Vec::new();
        values
            .try_reserve_exact(columns)
            .map_err(io::Error::other)?;
        values.resize(columns, 0.);
        grtrans_core::formatted::read_real_record(reader, &mut values, false)?;
        if !values.iter().all(|v| v.is_finite()) {
            return Err(invalid("nonfinite HARM3D header"));
        }
        let mut dimensions = [0; 3];
        for (n, &v) in dimensions.iter_mut().zip(&values[1..4]) {
            if v < 1. || v.fract() != 0. || v > i32::MAX as f64 {
                return Err(invalid("invalid HARM3D grid dimension"));
            }
            *n = v as usize;
        }
        let spin_col = if columns == 15 { 10 } else { 12 };
        Ok(Self {
            dimensions,
            start: std::array::from_fn(|i| values[4 + i] as f32),
            spacing: std::array::from_fn(|i| values[7 + i] as f32),
            spin: values[spin_col] as f32,
            gamma: values[spin_col + 1] as f32,
            h: values[columns - 2] as f32,
            time: values[0],
        })
    }
}

/// Residual used by the original linear polar-coordinate map.
pub fn polar_residual(x2: f64, theta: f64) -> f64 {
    theta - PI * x2
}

/// Convert BL radius, polar angle and (already transformed) azimuth to grid coordinates.
pub fn grid_coordinates(r: f32, theta: f32, phi: f32) -> [f32; 3] {
    [r.ln(), (f64::from(theta) / PI) as f32, phi]
}

/// Transform a four-vector from the linear modified Kerr–Schild grid to Kerr–Schild coordinates.
pub fn grid_vector_to_ks(mut vector: FourVector, r: f32) -> FourVector {
    vector.data[1] *= f64::from(r);
    vector.data[2] *= f64::from(PI as f32);
    vector
}

/// Byte order used by the Fortran runtime writing the sequential grid file.
#[derive(Clone, Copy, Debug)]
pub enum ByteOrder {
    Little,
    Big,
}

/// Read the three per-cell coordinate arrays from an independent HARM3D grid.
/// The caller supplies the grid dimensions from the separate formatted header.
pub fn read_grid(
    bytes: &[u8],
    dimensions: [usize; 3],
    order: ByteOrder,
) -> io::Result<[Vec<f32>; 3]> {
    let size = dimensions
        .into_iter()
        .try_fold(4usize, usize::checked_mul)
        .ok_or_else(|| invalid("HARM3D grid size overflow"))?;
    let mut records = Records::with_endian(bytes, matches!(order, ByteOrder::Little));
    let mut axes = [Vec::new(), Vec::new(), Vec::new()];
    for axis in &mut axes {
        let payload = records.logical_prefix(size)?;
        *axis = payload
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&v| f32::from_bits(records.u32(v)))
            .collect();
    }
    Ok(axes)
}

#[derive(Clone, Debug)]
pub struct Snapshot {
    time: Option<f64>,
    log_r: Vec<f32>,
    x2: Vec<f32>,
    phi: Vec<f32>,
    // Density, pressure, u^t, three LNRF velocities, four BL field components.
    cells: Vec<[f32; 10]>,
}

impl Snapshot {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        if args.nt != 1 {
            return Err("HARM3D currently supports fnt=1".into());
        }
        Self::read_at(args, spin, args.indf)
    }

    fn read_at(args: &FluidArgs, spin: f64, index: i32) -> Result<Self, String> {
        let mut file = BufReader::new(
            File::open(&args.hfile).map_err(|e| format!("HARM3D {}: {e}", args.hfile))?,
        );
        let header = GridHeader::read(&mut file, 15).map_err(|e| format!("HARM3D header: {e}"))?;
        let [nx, ny, nz] = header.dimensions;
        if header.dimensions.iter().any(|&n| n < 2) {
            return Err("HARM3D interpolation needs at least two cells per axis".into());
        }
        let n = nx
            .checked_mul(ny)
            .and_then(|v| v.checked_mul(nz))
            .ok_or("HARM3D cell count overflow")?;
        if (f64::from(header.spin) - spin).abs() > 1e-4 {
            return Err("HARM3D snapshot spin differs from camera spin".into());
        }
        let a = header.spin;
        let gamma = header.gamma;
        let path = format!("{}{index:03}.bin", args.dfile);
        let mut file =
            BufReader::new(File::open(&path).map_err(|e| format!("HARM3D {path}: {e}"))?);
        // Each stream begins with its own newline-terminated header.
        let mut line = Vec::new();
        file.by_ref()
            .take(65536)
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("HARM3D {path}: {e}"))?;
        if line.last() != Some(&b'\n') {
            return Err(format!("HARM3D {path}: missing snapshot header"));
        }
        let size = file.get_ref().metadata().map_err(|e| e.to_string())?.len();
        let offset = file.stream_position().map_err(|e| e.to_string())?;
        let expected = n
            .checked_mul(35 * 4)
            .ok_or("HARM3D snapshot size overflow")? as u64;
        if size.checked_sub(offset) != Some(expected) {
            return Err(format!(
                "HARM3D {path}: expected {n} cells of 35 float32 values"
            ));
        }
        // c76cb11 skips the metadata line on binary reads, leaving tcur
        // unassigned. The first field is simulation time on the ASCII path.
        let time = std::str::from_utf8(&line)
            .ok()
            .and_then(|s| {
                s.split(|c: char| c.is_whitespace() || c == ',')
                    .find(|v| !v.is_empty())
            })
            .and_then(|v| v.replace(['D', 'd'], "e").parse::<f64>().ok())
            .filter(|t| t.is_finite());
        let mut snapshot = Self {
            time,
            log_r: vec![0.; nx],
            x2: vec![0.; ny],
            phi: vec![0.; nz],
            cells: Vec::with_capacity(n),
        };
        for i in 0..nx {
            for j in 0..ny {
                for k in 0..nz {
                    let mut bytes = [0u8; 140];
                    file.read_exact(&mut bytes)
                        .map_err(|e| format!("HARM3D {path}: {e}"))?;
                    let col =
                        |c: usize| f32::from_le_bytes(bytes[c * 4..c * 4 + 4].try_into().unwrap());
                    let (log_r, x2, phi) = (col(3), col(4), col(5));
                    if j == 0 && k == 0 {
                        snapshot.log_r[i] = log_r;
                    }
                    if i == 0 && k == 0 {
                        snapshot.x2[j] = x2;
                    }
                    if i == 0 && j == 0 {
                        snapshot.phi[k] = phi;
                    }
                    if log_r != snapshot.log_r[i] || x2 != snapshot.x2[j] || phi != snapshot.phi[k]
                    {
                        return Err(format!(
                            "HARM3D {path}: inconsistent coordinates at ({i},{j},{k})"
                        ));
                    }
                    let r = log_r.exp();
                    let theta = (f64::from(x2) * PI) as f32;
                    let to_bl = |start| {
                        let grid = FourVector::flat([
                            f64::from(col(start)),
                            f64::from(col(start + 1)),
                            f64::from(col(start + 2)),
                            f64::from(col(start + 3)),
                        ]);
                        uks2ubl(&grid_vector_to_ks(grid, r), f64::from(r), f64::from(a)).data
                    };
                    let u = to_bl(18);
                    let b = to_bl(26);
                    let (vr, vt, vp) = lnrf_frame_f32(
                        (u[1] / u[0]) as f32,
                        (u[2] / u[0]) as f32,
                        (u[3] / u[0]) as f32,
                        r,
                        a,
                        theta,
                    );
                    snapshot.cells.push([
                        col(9),
                        (f64::from(col(10)).max(1e-18) * f64::from(gamma - 1.0)) as f32,
                        u[0] as f32,
                        vr,
                        vt,
                        vp,
                        b[0] as f32,
                        b[1] as f32,
                        b[2] as f32,
                        b[3] as f32,
                    ]);
                }
            }
        }
        for axis in [&snapshot.log_r, &snapshot.x2, &snapshot.phi] {
            if !axis.iter().all(|x| x.is_finite()) || axis.windows(2).any(|w| w[1] <= w[0]) {
                return Err(format!("HARM3D {path}: grid axes must increase"));
            }
        }
        Ok(snapshot)
    }

    pub fn fluid_vars(&self, x: &[FourVector], a: f32, f: &mut Fluid) {
        self.sample(x, a, f, None);
    }

    fn sample(
        &self,
        x: &[FourVector],
        a: f32,
        f: &mut Fluid,
        window: Option<&SnapshotWindow<Self>>,
    ) {
        let window_time = window.and_then(|w| w.reference_time(x, a).map(|t| (w, t)));
        let ny = self.x2.len();
        let nz = self.phi.len();
        let lower = |val: f32, axis: &[f32]| {
            ((val - axis[0]) / (axis[axis.len() - 1] - axis[0]) * (axis.len() - 1) as f32).floor()
                as isize
        };
        for (i, point) in x.iter().enumerate() {
            let r = point.data[1] as f32;
            let th = point.data[2] as f32;
            let phi = (bl2ks_phi(f64::from(r), f64::from(point.data[3] as f32), f64::from(a))
                as f32)
                .rem_euclid(std::f32::consts::TAU);
            let [log_r, x2, phi] = grid_coordinates(r, th, phi);
            let lr = lower(log_r, &self.log_r).clamp(0, self.log_r.len() as isize - 2) as usize;
            let raw_t = lower(x2, &self.x2);
            let lt = raw_t.clamp(0, ny as isize - 2) as usize;
            let ut = (raw_t + 1).clamp(0, ny as isize - 1) as usize;
            let raw_p = lower(phi, &self.phi);
            let lp = raw_p.rem_euclid(nz as isize) as usize;
            let up = (lp + 1) % nz;
            let p0 = if raw_p < 0 {
                self.phi[lp] - std::f32::consts::TAU
            } else {
                self.phi[lp]
            };
            let pd = (phi - p0) / (self.phi[1] - self.phi[0]);
            let theta_at = |j: usize| (f64::from(self.x2[j]) * PI) as f32;
            let dth = if lt == ut {
                2.0 * theta_at(0)
            } else {
                theta_at(ut) - theta_at(lt)
            };
            let td = (th - theta_at(lt)).abs() / dth;
            let r0 = self.log_r[lr].exp();
            let damp = r0 <= self.log_r[0].exp().max(1.0 + (1.0 - a * a).sqrt());
            let rd = if damp || r >= self.log_r[self.log_r.len() - 1].exp() {
                1.0
            } else {
                (r - r0) / (self.log_r[lr + 1].exp() - r0)
            };
            let scale = if damp { 1e-6 } else { 1.0 };
            let snapshot = window_time.map_or(self, |(w, start)| w.for_point(point, a, start, 0.0));
            let at = |ir: usize, it: usize, ip: usize| &snapshot.cells[(ir * ny + it) * nz + ip];
            let mix = |x: f32, y: f32, d: f32| (1.0 - d) * x + d * y;
            let value = |c: usize| {
                let slice = |ip| {
                    let lo = mix(at(lr, lt, ip)[c], at(lr, ut, ip)[c], td);
                    let hi = mix(at(lr + 1, lt, ip)[c], at(lr + 1, ut, ip)[c], td);
                    mix(lo, hi, rd)
                };
                mix(slice(lp), slice(up), pd)
            };
            f.rho[i] = value(0) * scale;
            f.p[i] = value(1) * scale;
            let inside = r.ln() > self.log_r[0];
            let velocities = if inside {
                [value(3), value(4), value(5)]
            } else {
                [0.0; 3]
            };
            let (vr, vt, vp) =
                lnrf_frame_inv_f32(velocities[0], velocities[1], velocities[2], r, a, th);
            let u0 = if inside { f64::from(value(2)) } else { 1.0 };
            let metric = blmetric_cov_f32(r, th, a);
            f.u[i].data = [
                u0,
                u0 * f64::from(vr),
                u0 * f64::from(vt),
                u0 * f64::from(vp),
            ];
            f.u[i].assign_metric(metric);
            f.b[i].data =
                std::array::from_fn(|c| if inside { f64::from(value(6 + c)) } else { 1.0 });
            f.b[i].assign_metric(metric);
            f.bmag[i] = (f.b[i].dot(&f.b[i]) as f32).max(0.0).sqrt() * scale;
        }
    }
}

impl TimedSnapshot for Snapshot {
    const MODEL: &'static str = "HARM3D";
    fn time(&self) -> Option<f64> {
        self.time
    }
    fn same_grid(&self, other: &Self) -> bool {
        self.log_r == other.log_r && self.x2 == other.x2 && self.phi == other.phi
    }
}

#[derive(Clone, Debug)]
pub struct Series {
    window: SnapshotWindow<Snapshot>,
    args: FluidArgs,
    spin: f64,
}

impl Series {
    pub fn load(args: &FluidArgs, spin: f64) -> Result<Self, String> {
        let window =
            SnapshotWindow::load(args.indf, args.nt, |i| Snapshot::read_at(args, spin, i))?;
        Ok(Self {
            window,
            args: args.clone(),
            spin,
        })
    }
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        self.window
            .advance(dt, |i| Snapshot::read_at(&self.args, self.spin, i))
    }
    pub fn fluid_vars(&self, x: &[FourVector], a: f32, f: &mut Fluid) {
        self.window.newest().sample(x, a, f, Some(&self.window))
    }
}

pub fn convert(f: &Fluid, sp: &SourceParams) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let mdot = G * sp.mbh * MSUN / C.powi(3);
    let (mut n, b, mut t) = scale_sim_units(sp.mbh, sp.mdot, mdot, &f.rho, &f.p, &f.bmag);
    let iharm = f.model == crate::fluid::model::IHARM;
    let harmpi = f.model == crate::fluid::model::HARMPI;
    let pressure: Vec<_>;
    let gas_pressure = if iharm {
        pressure = f.p.iter().map(|v| v * (f.gamma - 1.0)).collect();
        &pressure
    } else {
        &f.p
    };
    let trat = monika_e(
        &f.rho,
        gas_pressure,
        &f.bmag,
        1.0 / sp.muval - 1.0,
        sp.gminval * (1.0 / sp.muval - 1.0),
    );
    let mut nth = vec![0.0; n.len()];
    for i in 0..n.len() {
        let gmin = sp.gminval;
        if (iharm && gmin == -1.) || (harmpi && gmin < 0.) {
            let entropy = if gmin == -1. {
                &f.kela
            } else if gmin == -2. {
                &f.kel_extra[0]
            } else if gmin == -3. {
                &f.kel_extra[1]
            } else {
                &f.kel_extra[2]
            };
            let theta_e = MP / grtrans_core::constants::M
                * f64::from(entropy[i])
                * f64::from(f.rho[i]).powf(4. / 3. - 1.);
            t[i] = theta_e * grtrans_core::constants::M * grtrans_core::constants::C2
                / grtrans_core::constants::K;
        } else if harmpi && gmin < 1. {
            let sigma = f64::from(f.bmag[i]).powi(2) / f64::from(f.rho[i]) / 5.;
            t[i] *= sp.muval * (0.25 + 0.25 * (sigma / (2. + sigma)).sqrt());
        } else if iharm {
            if gmin >= 1. {
                t[i] = 2. * t[i] / 3. / (2. + trat[i]);
            }
        } else {
            t[i] /= 1. + trat[i];
        }
        if f64::from(f.bmag[i]).powi(2) / f64::from(f.rho[i]) > 1.0 {
            nth[i] = sp.jetalphaval * b[i].powi(2) / (8.0 * PI * sp.gminval) * (sp.p1 - 2.0)
                / (sp.p1 - 1.0)
                / 8.2e-7;
        }
        if b[i].powi(2) / (n[i] * MP * 8.988e20 * 4.0 * PI) >= sp.sigcut {
            n[i] = 0.0;
            t[i] = 1e9;
        }
    }
    (n, nth, b, t)
}
