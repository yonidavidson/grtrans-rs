//! Chandrasekhar (1960) table XXIV: degree of polarization of radiation
//! emerging from a semi-infinite electron-scattering atmosphere.
//!
//! Direct translation of `chandra_tab24.f90` (upstream GRTRANS). The table
//! data (`ch24_vals.txt`) is embedded from the upstream repository and is
//! loaded once on first use.

use crate::formatted::read_real_record;
use crate::interpolate::get_weight;
use std::{io, path::Path, sync::OnceLock};

/// Upstream table data, verbatim from `ch24_vals.txt`.
pub const CH24_VALS: &str = include_str!("../data/ch24_vals.txt");

#[derive(Debug)]
pub struct ChandraTable {
    /// mu = cos(viewing angle), ascending
    pub mu: Vec<f64>,
    /// total intensity
    pub i: Vec<f64>,
    /// degree of polarization
    pub delta: Vec<f64>,
}

impl ChandraTable {
    /// Parse the upstream table format: `npts` on the first line (the rest
    /// of that line is discarded, as with Fortran list-directed input),
    /// followed by three arrays: `mu`, `I`, `delta`.
    pub fn parse(data: &str) -> Self {
        Self::try_parse(data).expect("invalid Chandrasekhar table")
    }

    fn try_parse(data: &str) -> io::Result<Self> {
        let invalid = |msg| io::Error::new(io::ErrorKind::InvalidData, msg);
        use io::BufRead;
        let mut reader = io::Cursor::new(data.as_bytes());
        let mut header = String::new();
        let count = loop {
            header.clear();
            if reader.read_line(&mut header)? == 0 {
                return Err(invalid("missing Chandrasekhar table size"));
            }
            let text = header.split(['!', '/']).next().unwrap();
            if let Some(word) = text
                .split(|c: char| c == ',' || c.is_whitespace())
                .find(|s| !s.is_empty())
            {
                break word
                    .parse::<usize>()
                    .ok()
                    .filter(|&n| n >= 2 && n <= data.len())
                    .ok_or_else(|| invalid("invalid Chandrasekhar table size"))?;
            }
        };
        // Each READ discards the unused tail of the last physical line.
        let mut read = || {
            let mut values = vec![0.; count];
            read_real_record(&mut reader, &mut values, false)?;
            Ok::<_, io::Error>(values)
        };
        Ok(Self {
            mu: read()?,
            i: read()?,
            delta: read()?,
        })
    }
}

/// The embedded table (loaded once).
pub fn table() -> &'static ChandraTable {
    static TABLE: OnceLock<ChandraTable> = OnceLock::new();
    TABLE.get_or_init(|| ChandraTable::parse(CH24_VALS))
}

/// Interpolate intensity and polarization degree at `mu`
/// (upstream `interp_chandra_tab24`). Returned as `(I, delta)`.
pub fn interp_chandra_tab24(mu: f64) -> (f64, f64) {
    let t = table();
    let (weight, j) = get_weight(&t.mu, mu, 0);
    let j0 = (j - 1) as usize;
    let i = (1.0 - weight) * t.i[j0] + weight * t.i[j0 + 1];
    let del = (1.0 - weight) * t.delta[j0] + weight * t.delta[j0 + 1];
    (i, del)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_parses_and_interpolates() {
        let t = table();
        assert_eq!(t.mu.len(), 21);
        assert_eq!(t.mu[0], 0.0);
        assert_eq!(t.mu[20], 1.0);
        // endpoints exact
        let (i0, d0) = interp_chandra_tab24(0.0);
        assert!((i0 - 0.414410).abs() < 1e-6);
        assert!((d0 - 0.117130).abs() < 1e-6);
        let (i1, d1) = interp_chandra_tab24(1.0);
        assert!((i1 - 1.26938).abs() < 1e-5);
        assert!((d1 - 0.0).abs() < 1e-6);
        // midpoint
        let (i5, _) = interp_chandra_tab24(0.5);
        assert!((i5 - 0.86637).abs() < 1e-6);
    }
}

/// The embedded table as single-precision values (upstream reads
/// `ch_mu, ch_I, ch_delta` as default `real`).
fn table_f32() -> &'static ChandraTableF32 {
    static TABLE: OnceLock<ChandraTableF32> = OnceLock::new();
    TABLE.get_or_init(|| ChandraTableF32::from_table(table()).expect("invalid embedded table"))
}

/// Single-precision table (upstream `ch_mu`, `ch_I`, `ch_delta`).
#[derive(Debug)]
pub struct ChandraTableF32 {
    pub mu: Vec<f32>,
    pub i: Vec<f32>,
    pub delta: Vec<f32>,
}

/// Interpolate intensity and polarization degree in single precision,
/// exactly as upstream `interp_chandra_tab24` does (its arguments are
/// default `real`).
pub fn interp_chandra_tab24_f32(mu: f32) -> (f32, f32) {
    table_f32().interpolate(mu)
}

impl ChandraTableF32 {
    /// Load the list-directed table used by the original polarized disk model.
    pub fn read(path: &Path) -> io::Result<Self> {
        let data = std::fs::read_to_string(path)?;
        Self::from_table(&ChandraTable::try_parse(&data)?)
    }

    fn from_table(t: &ChandraTable) -> io::Result<Self> {
        let narrow = |v: &[f64]| v.iter().map(|&x| x as f32).collect::<Vec<_>>();
        let table = Self {
            mu: narrow(&t.mu),
            i: narrow(&t.i),
            delta: narrow(&t.delta),
        };
        let ascending = table.mu.windows(2).all(|w| w[0] < w[1]);
        let descending = table.mu.windows(2).all(|w| w[0] > w[1]);
        if !(ascending || descending)
            || !table
                .mu
                .iter()
                .chain(&table.i)
                .chain(&table.delta)
                .all(|x| x.is_finite())
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "expected finite table values and strictly monotone viewing cosines",
            ));
        }
        Ok(table)
    }

    /// Linearly interpolate the original single-precision columns.
    pub fn interpolate(&self, mu: f32) -> (f32, f32) {
        let (weight, j) = crate::interpolate::get_weight_f32(&self.mu, mu, 0);
        let j = (j - 1) as usize;
        let interp = |v: &[f32]| (1.0 - weight) * v[j] + weight * v[j + 1];
        (interp(&self.i), interp(&self.delta))
    }
}
