//! The 58-column compact-dump geometry stream read by read_harmpi_grid_file.
use crate::models::ByteOrder;
use std::io::{self, BufRead};

#[derive(Debug, Clone)]
pub struct GridPoint {
    /// Computational x1, x2, x3 followed by physical r, theta, phi.
    pub coordinates: [f32; 6],
    /// Covariant and contravariant metrics in packed upper-triangle order.
    pub metric_cov: [f32; 10],
    pub metric_con: [f32; 10],
    pub determinant: f32,
    /// Sixteen coordinate derivatives in the original DRDX order.
    pub derivatives: [f32; 16],
}

impl GridPoint {
    pub(super) fn vector_derivatives(&self) -> [f64; 3] {
        [5, 9, 10].map(|i| f64::from(self.derivatives[i]))
    }

    pub(super) fn from_row(row: &[f32]) -> Self {
        const UPPER: [usize; 10] = [0, 1, 2, 3, 5, 6, 7, 10, 11, 15];
        Self {
            coordinates: row[3..9].try_into().unwrap(),
            metric_cov: UPPER.map(|i| row[9 + i]),
            metric_con: UPPER.map(|i| row[25 + i]),
            determinant: row[41],
            derivatives: row[42..58].try_into().unwrap(),
        }
    }
}

/// Read the six coordinates, two metrics, metric determinant and coordinate
/// derivatives for each grid cell. The raw stream has a newline-terminated
/// prefix. The caller supplies dimensions and the byte order of the writer.
pub fn read_grid(
    reader: &mut impl BufRead,
    dimensions: [usize; 3],
    order: ByteOrder,
) -> io::Result<Vec<GridPoint>> {
    let count = dimensions
        .into_iter()
        .try_fold(1usize, usize::checked_mul)
        .filter(|&n| n > 0)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid HARMPI grid dimensions",
            )
        })?;
    reader.skip_until(b'\n')?;
    let mut grid = Vec::new();
    let mut bytes = [0u8; 58 * 4];
    for _ in 0..count {
        reader.read_exact(&mut bytes)?;
        let words: [f32; 58] = std::array::from_fn(|i| order.float32(bytes.as_chunks::<4>().0[i]));
        grid.push(GridPoint::from_row(&words));
    }
    Ok(grid)
}
