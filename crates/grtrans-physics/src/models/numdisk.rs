//! Tabulated disk in the upstream NUMDISK unformatted record layout.
use super::thindisk::orbital_frequency;
use crate::fluid::Fluid;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, calc_polvec, calc_rms};
use std::{fs, io, path::Path};

#[derive(Clone, Debug)]
pub struct Numdisk {
    nr: usize,
    nphi: usize,
    log_r_bounds: [f32; 2],
    phi_bounds: [f32; 2],
    temperatures: Vec<f32>,
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

impl Numdisk {
    pub fn read(path: &Path, temperature_scale: f32, radius_scale: f32) -> io::Result<Self> {
        let bytes = fs::read(path)?;
        let decode = match bytes.get(..4) {
            Some([4, 0, 0, 0]) => u32::from_le_bytes,
            Some([0, 0, 0, 4]) => u32::from_be_bytes,
            _ => return Err(invalid("expected a four-byte dimension record")),
        };
        let mut remaining = bytes.as_slice();
        let mut record = |size: usize| -> io::Result<&[u8]> {
            let Some((marker, tail)) = remaining.split_first_chunk::<4>() else {
                return Err(invalid("missing record marker"));
            };
            if decode(*marker) as usize != size {
                return Err(invalid("unexpected record length"));
            }
            let (payload, tail) = tail
                .split_at_checked(size)
                .ok_or_else(|| invalid("truncated record"))?;
            let (end, rest) = tail
                .split_first_chunk::<4>()
                .ok_or_else(|| invalid("missing final record marker"))?;
            if end != marker {
                return Err(invalid("record markers disagree"));
            }
            remaining = rest;
            Ok(payload)
        };
        let nr = decode(record(4)?.try_into().unwrap()) as usize;
        let nphi = decode(record(4)?.try_into().unwrap()) as usize;
        if nr < 2 || nphi < 2 {
            return Err(invalid("NUMDISK needs at least two radii and azimuths"));
        }
        let cells = nr
            .checked_mul(nphi)
            .ok_or_else(|| invalid("grid too large"))?;
        let size = cells
            .checked_mul(12)
            .ok_or_else(|| invalid("grid too large"))?;
        let data = record(size)?.as_chunks::<4>().0;
        let (radii, rest) = data.split_at(cells);
        let (azimuths, temps) = rest.split_at(cells);
        let value = |word| f32::from_bits(decode(word));
        let log_r_bounds = [radii[0], radii[nr - 1]].map(|w| (value(w) * radius_scale).ln());
        let phi_bounds = [azimuths[0], azimuths[(nphi - 1) * nr]].map(value);
        for bounds in [log_r_bounds, phi_bounds] {
            if !bounds.iter().all(|x| x.is_finite()) || bounds[0] >= bounds[1] {
                return Err(invalid("invalid NUMDISK coordinate bounds"));
            }
        }
        let temperatures = temps
            .iter()
            .map(|&w| value(w) * temperature_scale)
            .collect();
        Ok(Self {
            nr,
            nphi,
            log_r_bounds,
            phi_bounds,
            temperatures,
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
        let phi = (phi + 12.0 * std::f32::consts::PI) % std::f32::consts::TAU;
        let ip = (((phi - pmin) / (pmax - pmin)) * (self.nphi - 1) as f32) as usize;
        // numdisk_vals selects the lower cell and wraps the final azimuth bin.
        let ip = if ip < self.nphi - 1 { ip } else { 0 };
        self.temperatures[ip * self.nr + ir]
    }

    pub fn fluid_vars(&self, x: &[FourVector], k: &[FourVector], a: f32, f: &mut Fluid) {
        let rms = calc_rms(f64::from(a)) as f32;
        for (i, (x, k)) in x.iter().zip(k).enumerate() {
            let r = x.data[1] as f32;
            f.rho[i] = self.temperature(r, x.data[3] as f32);
            let omega = orbital_frequency(r, std::f32::consts::FRAC_PI_2, a, rms);
            let metric = blmetric_cov_f32(r, x.data[2] as f32, a);
            let m = metric.0;
            let ut = (-1.0
                / (m[0] + 2.0 * m[3] * f64::from(omega) + f64::from(m[9] as f32 * omega * omega)))
            .sqrt();
            f.u[i].assign_metric(metric);
            f.u[i].data = [ut, 0.0, 0.0, f64::from(omega) * ut];
            f.b[i] = calc_polvec(x.data[1], x.data[2].cos(), k, f64::from(a), 0.0);
        }
    }
}
