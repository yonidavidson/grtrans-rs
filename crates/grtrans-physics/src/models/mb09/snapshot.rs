//! Sequential MB09 primitives and the upstream Boyer–Lindquist normalization.
use super::super::records::{invalid, Records};
use grtrans_core::kerr::blmetric_cov;
use std::{borrow::Cow, io};

#[derive(Clone, Copy, Debug)]
pub struct SnapshotCell {
    pub density: f32,
    pub pressure: f32,
    /// Contravariant time component of the fluid four-velocity.
    pub u_time: f32,
    /// dr/dt, dθ/dt, dφ/dt before transformation to the local frame.
    pub coordinate_velocity: [f32; 3],
    /// Contravariant magnetic four-vector in t, r, θ, φ order.
    pub magnetic: [f32; 4],
}

pub(super) struct SnapshotRecords<'a> {
    records: Records<'a>,
    data: Cow<'a, [u8]>,
    cells: usize,
}

impl<'a> SnapshotRecords<'a> {
    pub(super) fn read(bytes: &'a [u8], cells: usize) -> io::Result<Self> {
        Records::detect(bytes, |mut records| {
            let header = records.logical_prefix(4)?;
            let count = records.u32(header.as_ref().try_into().unwrap()) as usize;
            if count > i32::MAX as usize || cells.checked_mul(9) != Some(count) {
                return Err(invalid("MB09 snapshot count differs from grid"));
            }
            let size = count
                .checked_mul(4)
                .ok_or_else(|| invalid("snapshot size overflow"))?;
            let data = records.logical_prefix(size)?;
            Ok(Self {
                records,
                data,
                cells,
            })
        })
    }
    pub(super) fn cell(&self, index: usize, r: f64, theta: f64, spin: f64) -> SnapshotCell {
        let words = self.data.as_chunks::<4>().0;
        let field = |k: usize| f32::from_bits(self.records.u32(words[k * self.cells + index]));
        let [vr, vt, vp] = [field(2), field(3), field(4)];
        let g = blmetric_cov(r, theta, spin).0.map(|v| v as f32);
        let norm = g[0] + 2. * g[3] * vp + vr * vr * g[4] + g[7] * (vt * vt) + g[9] * (vp * vp);
        SnapshotCell {
            density: field(0),
            pressure: field(1),
            u_time: 1. / (-norm).sqrt(),
            coordinate_velocity: [vr, vt, vp],
            magnetic: [field(5), field(6), field(7), field(8)],
        }
    }
}

/// Read the original nine stored fields and compute u^t using the physical
/// radius and polar angle of each cell, in the order used by the dump.
pub fn read_snapshot(
    bytes: &[u8],
    radii: &[f64],
    polar_angles: &[f64],
    spin: f64,
) -> io::Result<Vec<SnapshotCell>> {
    if radii.len() != polar_angles.len() {
        return Err(invalid("MB09 radius and polar angle counts differ"));
    }
    let records = SnapshotRecords::read(bytes, radii.len())?;
    Ok(radii
        .iter()
        .zip(polar_angles)
        .enumerate()
        .map(|(i, (&r, &theta))| records.cell(i, r, theta, spin))
        .collect())
}
