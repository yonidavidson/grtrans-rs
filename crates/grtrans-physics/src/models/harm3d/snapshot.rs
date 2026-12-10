//! Standalone readback of the two Chris White 35-column snapshot formats.
use super::{grid_vector_to_ks, input::Cell, invalid, ByteOrder};
use grtrans_core::formatted::read_real_record;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{blmetric_cov_f32, uks2ubl};
use std::io::{self, BufRead, Read};

/// Fields returned by read_harm3d_data, before applying the energy floor
/// or transforming the two grid-basis four-vectors.
#[derive(Clone, Copy, Debug)]
pub struct BinaryCell {
    pub grid: [f32; 6],
    pub density: f32,
    pub energy: f32,
    pub velocity: [f32; 4],
    pub magnetic: [f32; 4],
}

impl BinaryCell {
    pub(super) fn read(reader: &mut impl Read, order: ByteOrder) -> io::Result<Self> {
        let mut bytes = [0; 140];
        reader.read_exact(&mut bytes)?;
        let words = bytes.as_chunks::<4>().0;
        let col = |i: usize| order.float32(words[i]);
        Ok(Self {
            grid: std::array::from_fn(|i| col(3 + i)),
            density: col(9),
            energy: col(10),
            velocity: std::array::from_fn(|i| col(18 + i)),
            magnetic: std::array::from_fn(|i| col(26 + i)),
        })
    }

    /// Apply read_harm3d_data_file's binary grid convention and convert to BL.
    pub fn to_snapshot(&self, spin: f32) -> SnapshotCell {
        Cell::from(*self).to_snapshot(spin)
    }
}

/// Values returned by read_harm3d_data_file. Energy has the upstream floor
/// and the two contravariant vectors carry their local Boyer–Lindquist metric.
#[derive(Clone, Copy, Debug)]
pub struct SnapshotCell {
    pub coordinates: [f32; 3],
    pub radius: f32,
    pub theta: f32,
    pub phi: f32,
    pub density: f64,
    pub energy: f64,
    pub velocity: FourVector,
    pub magnetic: FourVector,
}

impl Cell {
    pub(super) fn to_snapshot(&self, spin: f32) -> SnapshotCell {
        let r = self.radius;
        let metric = blmetric_cov_f32(r, self.theta, spin);
        let vector = |v| {
            let ks = grid_vector_to_ks(FourVector::flat(v), r);
            let mut bl = uks2ubl(&ks, f64::from(r), f64::from(spin));
            bl.metric = metric;
            bl
        };
        SnapshotCell {
            coordinates: self.coordinates,
            radius: r,
            theta: self.theta,
            phi: self.phi,
            density: self.density,
            energy: self.energy.max(f64::from(1e-18_f32)),
            velocity: vector(self.velocity),
            magnetic: vector(self.field),
        }
    }
}

fn cell_count(dimensions: [usize; 3]) -> io::Result<usize> {
    if dimensions.contains(&0) {
        return Err(invalid("HARM3D grid dimensions must be positive"));
    }
    dimensions
        .into_iter()
        .try_fold(1usize, usize::checked_mul)
        .ok_or_else(|| invalid("HARM3D cell count overflow"))
}

/// Skip the newline-terminated header and read the binary primitives, with
/// azimuth varying fastest. Trailing bytes remain in the reader.
pub fn read_binary_primitives(
    reader: &mut impl BufRead,
    dimensions: [usize; 3],
    order: ByteOrder,
) -> io::Result<Vec<BinaryCell>> {
    let count = cell_count(dimensions)?;
    reader.skip_until(b'\n')?;
    let mut cells = Vec::new();
    for _ in 0..count {
        cells.push(BinaryCell::read(reader, order)?);
    }
    Ok(cells)
}

/// Read the timestamp and the transformed cells of a formatted snapshot.
/// Each radial/polar slab is one Fortran list-directed read.
pub fn read_formatted_snapshot(
    reader: &mut impl BufRead,
    dimensions: [usize; 3],
    spin: f32,
) -> io::Result<(f64, Vec<SnapshotCell>)> {
    let count = cell_count(dimensions)?;
    let nz = dimensions[2];
    let mut header = [0.; 15];
    read_real_record(reader, &mut header, false)?;
    let mut slab = super::input::new_slab(nz)?;
    let mut cells = Vec::new();
    for _ in 0..count / nz {
        read_real_record(reader, &mut slab, false)?;
        cells.extend(
            slab.chunks_exact(35)
                .map(|row| Cell::from_row(row).to_snapshot(spin)),
        );
    }
    Ok((header[0], cells))
}
