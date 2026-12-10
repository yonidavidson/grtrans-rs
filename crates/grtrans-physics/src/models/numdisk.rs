//! Tabulated disk in the upstream NUMDISK unformatted record layout.
use super::records::{invalid, Records};
use super::thindisk::{disk_velocity, orbital_frequency};
use crate::fluid::Fluid;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, calc_polvec, calc_rms};
use std::{borrow::Cow, fs, io, path::Path};

/// Per-cell arrays returned by the Fortran NUMDISK initializer, radius varying fastest.
#[derive(Clone, Debug)]
pub struct TemperatureTable {
    /// Number of radii and azimuths.
    pub dimensions: [usize; 2],
    pub radii: Vec<f32>,
    pub azimuths: Vec<f32>,
    pub temperatures: Vec<f32>,
}

struct TableRecords<'a> {
    records: Records<'a>,
    dimensions: [usize; 2],
    data: Cow<'a, [u8]>,
}

impl<'a> TableRecords<'a> {
    fn read(bytes: &'a [u8]) -> io::Result<Self> {
        Records::detect(bytes, |mut records| {
            let mut dimension = || -> io::Result<usize> {
                let word = records.logical_prefix(4)?;
                let n = records.u32(word.as_ref().try_into().unwrap()) as i32;
                usize::try_from(n).map_err(|_| invalid("negative NUMDISK dimension"))
            };
            let dimensions = [dimension()?, dimension()?];
            let size = dimensions[0]
                .checked_mul(dimensions[1])
                .and_then(|n| n.checked_mul(12))
                .ok_or_else(|| invalid("grid too large"))?;
            let data = records.logical_prefix(size)?;
            Ok(Self {
                records,
                dimensions,
                data,
            })
        })
    }

    fn column(&self, index: usize) -> &[[u8; 4]] {
        let cells = self.dimensions[0] * self.dimensions[1];
        &self.data.as_chunks::<4>().0[index * cells..(index + 1) * cells]
    }

    fn value(&self, word: [u8; 4]) -> f32 {
        f32::from_bits(self.records.u32(word))
    }

    fn temperatures(&self, scale: f32) -> Vec<f32> {
        self.column(2)
            .iter()
            .map(|&w| self.value(w) * scale)
            .collect()
    }
}

impl TemperatureTable {
    /// Allocate the three writable NUMDISK columns, with radius varying fastest.
    /// Empty axes are valid for table storage. Rust initializes new cells to zero.
    pub fn allocate(nr: usize, nphi: usize) -> io::Result<Self> {
        let cells = nr
            .checked_mul(nphi)
            .ok_or_else(|| invalid("grid too large"))?;
        let column = || -> io::Result<Vec<f32>> {
            let mut values = Vec::new();
            values
                .try_reserve_exact(cells)
                .map_err(|_| invalid("NUMDISK table allocation failed"))?;
            values.resize(cells, 0.);
            Ok(values)
        };
        Ok(Self {
            dimensions: [nr, nphi],
            radii: column()?,
            azimuths: column()?,
            temperatures: column()?,
        })
    }

    /// Decode four-byte sequential records in either byte order. Scales apply
    /// to the stored temperatures and radii in single precision.
    pub fn read(bytes: &[u8], temperature_scale: f32, radius_scale: f32) -> io::Result<Self> {
        let table = TableRecords::read(bytes)?;
        Ok(Self {
            dimensions: table.dimensions,
            radii: table
                .column(0)
                .iter()
                .map(|&w| table.value(w) * radius_scale)
                .collect(),
            azimuths: table.column(1).iter().map(|&w| table.value(w)).collect(),
            temperatures: table.temperatures(temperature_scale),
        })
    }
}

#[derive(Clone, Debug)]
pub struct Numdisk {
    nr: usize,
    nphi: usize,
    log_r_bounds: [f32; 2],
    phi_bounds: [f32; 2],
    temperatures: Vec<f32>,
}

impl Numdisk {
    pub fn read(path: &Path, temperature_scale: f32, radius_scale: f32) -> io::Result<Self> {
        Self::from_bytes(&fs::read(path)?, temperature_scale, radius_scale)
    }

    /// Load a temperature table for sampling and camera use.
    pub fn from_bytes(bytes: &[u8], temperature_scale: f32, radius_scale: f32) -> io::Result<Self> {
        let table = TableRecords::read(bytes)?;
        let [nr, nphi] = table.dimensions;
        if nr < 2 || nphi < 2 {
            return Err(invalid("NUMDISK needs at least two radii and azimuths"));
        }
        let radii = table.column(0);
        let azimuths = table.column(1);
        let log_r_bounds = [radii[0], radii[nr - 1]].map(|w| (table.value(w) * radius_scale).ln());
        let phi_bounds = [azimuths[0], azimuths[(nphi - 1) * nr]].map(|w| table.value(w));
        for bounds in [log_r_bounds, phi_bounds] {
            if !bounds.iter().all(|x| x.is_finite()) || bounds[0] >= bounds[1] {
                return Err(invalid("invalid NUMDISK coordinate bounds"));
            }
        }
        Ok(Self {
            nr,
            nphi,
            log_r_bounds,
            phi_bounds,
            temperatures: table.temperatures(temperature_scale),
        })
    }

    fn temperature(&self, r: f32, phi: f32) -> f32 {
        let lr = r.ln();
        let [rmin, rmax] = self.log_r_bounds;
        // Fortran uses a unit-temperature floor inside the grid and leaves
        // out-of-range radial subscripts unchecked. Extend the floor outside.
        if !lr.is_finite() || lr <= rmin || lr > rmax {
            return 1.0;
        }
        let ir = (((lr - rmin) / (rmax - rmin)) * (self.nr - 1) as f32) as usize;
        let [pmin, pmax] = self.phi_bounds;
        let ip = (((phi - pmin) / (pmax - pmin)) * (self.nphi - 1) as f32) as usize;
        // numdisk_vals selects the lower cell and wraps the final azimuth bin.
        let ip = if ip < self.nphi - 1 { ip } else { 0 };
        self.temperatures[ip * self.nr + ir]
    }

    /// Sample (radius, azimuth) points as in numdisk_vals. Each result is
    /// (temperature, angular velocity). Direct callers supply table azimuths.
    pub fn sample(&self, points: &[[f32; 2]], spin: f32) -> Vec<(f32, f32)> {
        let rms = calc_rms(f64::from(spin)) as f32;
        points
            .iter()
            .map(|&[r, phi]| self.sample_point(r, phi, spin, rms))
            .collect()
    }

    fn sample_point(&self, r: f32, phi: f32, spin: f32, rms: f32) -> (f32, f32) {
        (
            self.temperature(r, phi),
            orbital_frequency(r, std::f32::consts::FRAC_PI_2, spin, rms),
        )
    }

    pub fn fluid_vars(&self, x: &[FourVector], k: &[FourVector], a: f32, f: &mut Fluid) {
        let rms = calc_rms(f64::from(a)) as f32;
        for (i, (x, k)) in x.iter().zip(k).enumerate() {
            let r = x.data[1] as f32;
            let phi = (x.data[3] as f32 + 12.0 * std::f32::consts::PI) % std::f32::consts::TAU;
            let (temperature, omega) = self.sample_point(r, phi, a, rms);
            f.rho[i] = temperature;
            let metric = blmetric_cov_f32(r, x.data[2] as f32, a);
            f.u[i] = disk_velocity(metric, omega);
            f.b[i] = calc_polvec(x.data[1], x.data[2].cos(), k, f64::from(a), 0.0);
        }
    }
}
