//! Standalone formatted KORAL arrays before camera scaling and frame transforms.
use super::{Geometry, Grid, Header};
use grtrans_core::formatted::read_real_record;
use std::io::BufRead;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DumpLayout {
    Axisymmetric,
    VolumeShort,
    VolumeLong,
}

#[derive(Debug, Clone)]
pub struct DumpCell {
    pub x1: f32,
    pub x2: f32,
    pub radius: f32,
    pub theta: f32,
    /// Simulation x3 and Boyer–Lindquist phi, respectively, on a volume.
    pub azimuth: Option<[f32; 2]>,
    pub density: f64,
    pub electron_temperature: f64,
    /// Extra thermodynamic field from the volume dump (Be in GRTRANS).
    pub be: Option<f64>,
    pub velocity: [f64; 4],
    pub magnetic_field: [f64; 4],
}

#[derive(Debug, Clone)]
pub struct RawDump {
    pub header: Header,
    /// Polar angle varies fastest, then radius, then azimuth.
    pub cells: Vec<DumpCell>,
    /// Cell-major, with header.grid.bins entries per cell.
    pub electron_bins: Vec<f64>,
}

impl DumpLayout {
    pub(super) fn width(self, bins: usize) -> Result<usize, String> {
        match (self, bins) {
            (Self::VolumeShort, 0) => Ok(23),
            (Self::VolumeShort, _) => {
                Err("the short KORAL3D layout has no electron-bin columns".into())
            }
            (_, 0) => Ok(38),
            _ => 42usize
                .checked_add(bins)
                .ok_or_else(|| "KORAL row width overflow".into()),
        }
    }

    // Callers establish the complete row width once for the dump.
    pub(super) fn cell(self, row: &[f64]) -> DumpCell {
        let volume = self != Self::Axisymmetric;
        let (mag, temp, be) = if self == Self::VolumeShort {
            (15, 20, 21)
        } else {
            (24, 32, 31)
        };
        let r = 5 + usize::from(volume);
        DumpCell {
            x1: row[3] as f32,
            x2: row[4] as f32,
            radius: row[r] as f32,
            theta: row[r + 1] as f32,
            azimuth: volume.then(|| [row[5] as f32, row[8] as f32]),
            density: row[9],
            electron_temperature: row[temp],
            be: volume.then(|| row[be]),
            velocity: row[11..15].try_into().unwrap(),
            magnetic_field: row[mag..mag + 4].try_into().unwrap(),
        }
    }
}

impl RawDump {
    /// Read the native formatted records, which may span lines or hold several
    /// cells on one line. Each Fortran READ consumes one full polar column.
    pub fn read(
        reader: &mut impl BufRead,
        layout: DumpLayout,
        binned: bool,
    ) -> Result<Self, String> {
        let geometry = if layout == DumpLayout::Axisymmetric {
            Geometry::Axisymmetric
        } else {
            Geometry::Volume
        };
        let header = Header::read(reader, geometry, binned)?;
        let mut cells = Vec::new();
        let mut electron_bins = Vec::new();
        visit_columns(reader, &header.grid, layout, |_, _, _, row| {
            cells.push(layout.cell(row));
            if binned {
                electron_bins.extend_from_slice(&row[42..]);
            }
            Ok(())
        })?;
        Ok(Self {
            header,
            cells,
            electron_bins,
        })
    }
}

pub(super) fn visit_columns(
    reader: &mut impl BufRead,
    grid: &Grid,
    layout: DumpLayout,
    mut visit: impl FnMut(usize, usize, usize, &[f64]) -> Result<(), String>,
) -> Result<(), String> {
    let width = layout.width(grid.bins)?;
    let count = width
        .checked_mul(grid.nth)
        .ok_or("KORAL polar column size overflow")?;
    let mut values = Vec::new();
    values
        .try_reserve_exact(count)
        .map_err(|_| "cannot allocate KORAL polar column")?;
    values.resize(count, 0.);
    for plane in 0..grid.nphi {
        for radial in 0..grid.nr {
            read_real_record(reader, &mut values, false)
                .map_err(|e| format!("KORAL polar column ({radial},{plane}): {e}"))?;
            for (polar, row) in values.chunks_exact(width).enumerate() {
                visit(plane, radial, polar, row)?;
            }
        }
    }
    Ok(())
}
