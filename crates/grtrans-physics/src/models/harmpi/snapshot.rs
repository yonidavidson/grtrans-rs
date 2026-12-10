//! Full and compact HARMPI stream readback before camera interpolation.
use super::{DumpHeader, Geometry, GridPoint, Header};
use crate::models::ByteOrder;
use grtrans_core::{four_vector::FourVector, kerr::blmetric_cov_f32};
use std::io::{self, BufRead, Read};

/// One cell returned by the standalone reader, in the dump's original order.
#[derive(Clone, Copy, Debug)]
pub struct SnapshotCell {
    /// x1, x2, x3, radius, polar angle and azimuth.
    pub coordinates: [f32; 6],
    pub density: f64,
    /// Internal energy before multiplication by the adiabatic index minus one.
    pub energy: f64,
    pub velocity: FourVector,
    pub magnetic: FourVector,
    /// Entropy fields A through D for electron-heated or conducting dumps.
    pub entropy: Option<[f64; 4]>,
}

pub(super) struct DecodedCell {
    pub coordinates: [f32; 6],
    pub density: f32,
    pub energy: f32,
    pub velocity: [f64; 4],
    pub magnetic: [f64; 4],
    pub entropy: Option<[f32; 4]>,
}

impl Header {
    pub(super) fn decode(&self, row: &[f32], geometry: Option<&Geometry>) -> DecodedCell {
        let (coordinates, density, energy, entropy, u, b) = if let Some(g) = geometry {
            let (u, b) = g.vectors(row);
            (g.coordinates, row[0], row[1], 10, u, b)
        } else {
            let v = self.velocity;
            (
                row[3..9].try_into().unwrap(),
                row[9],
                row[10],
                17,
                std::array::from_fn(|j| f64::from(row[v + j])),
                std::array::from_fn(|j| f64::from(row[v + 8 + j])),
            )
        };
        let derivatives = self.derivatives(&coordinates, geometry);
        DecodedCell {
            coordinates,
            density,
            energy: energy.max(0.),
            velocity: self.vector(u, &coordinates, derivatives),
            magnetic: self.vector(b, &coordinates, derivatives),
            entropy: self
                .heated
                .then(|| row[entropy..entropy + 4].try_into().unwrap()),
        }
    }
}

pub(super) fn read_words(
    reader: &mut impl Read,
    bytes: &mut [u8],
    row: &mut [f32],
    order: ByteOrder,
) -> io::Result<()> {
    reader.read_exact(bytes)?;
    for (word, &raw) in row.iter_mut().zip(bytes.as_chunks::<4>().0) {
        *word = order.float32(raw);
    }
    Ok(())
}

/// Read the newline-prefixed binary stream, with azimuth varying fastest.
/// Supply one geometry point per compact-dump cell and no grid for a full dump.
/// The two vectors carry the local Boyer–Lindquist metric. Trailing bytes
/// remain in the reader after the declared number of cells.
pub fn read_snapshot(
    reader: &mut impl BufRead,
    metadata: &DumpHeader,
    grid: Option<&[GridPoint]>,
    order: ByteOrder,
) -> io::Result<Vec<SnapshotCell>> {
    let invalid = |e: String| io::Error::new(io::ErrorKind::InvalidInput, e);
    let header = Header::from_metadata(metadata).map_err(invalid)?;
    let count = header.count().map_err(invalid)?;
    if header.small != grid.is_some() || grid.is_some_and(|g| g.len() != count) {
        return Err(invalid(
            "HARMPI grid must match the compact dump dimensions".into(),
        ));
    }
    reader.skip_until(b'\n')?;
    let mut cells = Vec::new();
    let mut bytes = vec![0u8; 4 * header.columns];
    let mut row = vec![0f32; header.columns];
    for i in 0..count {
        read_words(reader, &mut bytes, &mut row, order)?;
        let geometry = grid.map(|g| Geometry::from(&g[i]));
        let decoded = header.decode(&row, geometry.as_ref());
        let xyz = decoded.coordinates;
        let metric = blmetric_cov_f32(xyz[3], xyz[4], header.spin);
        cells.push(SnapshotCell {
            coordinates: xyz,
            density: f64::from(decoded.density),
            energy: f64::from(decoded.energy),
            velocity: FourVector::new(decoded.velocity, metric),
            magnetic: FourVector::new(decoded.magnetic, metric),
            entropy: decoded.entropy.map(|fields| fields.map(f64::from)),
        });
    }
    Ok(cells)
}
