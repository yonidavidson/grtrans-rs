//! Formatted ray records from the standalone Fortran geodesic loader.
use grtrans_core::interpolate::hunt;
use std::io::{self, BufRead};

/// Only the quantities present in the original file. Wave vectors and a
/// metric are absent from this format; turning markers are double precision.
#[derive(Clone, Debug)]
pub struct TabulatedRay {
    pub alpha: f64,
    pub beta: f64,
    pub x: Vec<[f64; 4]>,
    pub lambda: Vec<f64>,
    pub polar_turns: Vec<f64>,
    pub radial_turns: Vec<f64>,
}

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn record<const N: usize>(
    reader: &mut impl BufRead,
    previous: Option<[f64; N]>,
) -> io::Result<[f64; N]> {
    let mut values = previous.unwrap_or([0.; N]);
    grtrans_core::formatted::read_real_record(reader, &mut values, previous.is_some())?;
    Ok(values)
}

impl TabulatedRay {
    /// Read one ray, leaving the reader at the next ray's header. The first
    /// coordinate time is reset to zero, as in upstream load_geodesic.
    pub fn read(reader: &mut impl BufRead) -> io::Result<Self> {
        let [alpha, beta, n] = record(reader, None)?;
        if !n.is_finite() || !(1. ..=i32::MAX as f64).contains(&n) {
            return Err(invalid("invalid geodesic sample count"));
        }
        let mut ray = Self {
            alpha,
            beta,
            x: Vec::new(),
            lambda: Vec::new(),
            polar_turns: Vec::new(),
            radial_turns: Vec::new(),
        };
        let mut previous = None;
        for _ in 0..n as i32 {
            let row = record(reader, previous)?;
            previous = Some(row);
            let [u, mu, time, phi, lambda, polar, radial] = row;
            ray.x.push([time, u.recip(), mu.acos(), phi]);
            ray.lambda.push(lambda);
            ray.polar_turns.push(polar);
            ray.radial_turns.push(radial);
        }
        ray.x[0][0] = 0.;
        Ok(ray)
    }

    /// Return the original initialize_geodesic status for a file-backed ray.
    /// The native test uses the sum of all Boyer–Lindquist radii.
    pub fn status(&self) -> i32 {
        if self.x.iter().map(|point| point[1]).sum::<f64>() < 0.0 {
            -1
        } else {
            1
        }
    }

    /// Interpolate a tabulated position with the same one-based bracket as interp_geo_point.
    pub fn position_at(&self, lambda: f64, index: &mut isize) -> Option<[f64; 4]> {
        let (lo, w) = bracket(&self.lambda, lambda, index)?;
        let (a, b) = (self.x.get(lo)?, self.x.get(lo + 1)?);
        Some(std::array::from_fn(|i| (1. - w) * a[i] + w * b[i]))
    }
}

pub(super) fn bracket(mesh: &[f64], lambda: f64, index: &mut isize) -> Option<(usize, f64)> {
    if mesh.len() < 2 || !lambda.is_finite() {
        return None;
    }
    let j = hunt(mesh, lambda, *index);
    if j < 1 || j as usize >= mesh.len() {
        return None;
    }
    let lo = j as usize - 1;
    let width = mesh[lo + 1] - mesh[lo];
    if width == 0. {
        return None;
    }
    *index = j;
    Some((lo, (lambda - mesh[lo]) / width))
}
