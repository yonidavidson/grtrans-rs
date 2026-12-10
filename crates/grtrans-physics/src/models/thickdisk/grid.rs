//! Read the 53-column or wider grid dump consumed by read_thickdisk_grid_file.
use super::Header;
use crate::models::ByteOrder;
use grtrans_core::formatted::read_real_vec;

/// THICKDISK list-directed records or binary cells in the writer's byte order.
#[derive(Clone, Copy, Debug)]
pub enum DumpFormat {
    Formatted,
    Binary(ByteOrder),
}

/// Header and six coordinate arrays returned by the native grid-file routine.
/// Each cell contains x1, x2, x3, radius, polar angle and azimuth. x1 varies fastest.
#[derive(Clone, Debug)]
pub struct GridDump {
    pub header: Header,
    pub coordinates: Vec<[f64; 6]>,
}

pub(super) fn binary_coordinates(
    body: &[u8],
    columns: usize,
    count: usize,
    order: ByteOrder,
) -> Result<impl Iterator<Item = [f64; 6]> + '_, String> {
    let stride = columns
        .checked_mul(8)
        .ok_or("THICKDISK grid stride overflow")?;
    let required = count
        .checked_mul(stride)
        .ok_or("THICKDISK grid length overflow")?;
    let body = body
        .get(..required)
        .ok_or("truncated THICKDISK binary grid")?;
    Ok(body.chunks_exact(stride).map(move |row| {
        let words = row.as_chunks::<8>().0;
        std::array::from_fn(|j| match order {
            ByteOrder::Little => f64::from_le_bytes(words[j + 3]),
            ByteOrder::Big => f64::from_be_bytes(words[j + 3]),
        })
    }))
}

/// Read the standalone geometry dump. The binary reader uses the byte offset
/// reported by the native 30-field header parser. The formatted reader consumes
/// one radial slab per list-directed read, including continuation records.
pub fn read_grid_dump(data: &[u8], format: DumpFormat) -> Result<GridDump, String> {
    let mut body = data;
    let header = Header::read(&mut body)?;
    if header.columns < 53 {
        return Err("THICKDISK grid requires at least 53 columns".into());
    }
    let count = header.count()?;
    let coordinates = match format {
        DumpFormat::Binary(order) => {
            let binary = data
                .get(header.legacy_header_length..)
                .ok_or("invalid THICKDISK grid byte offset")?;
            binary_coordinates(binary, header.columns, count, order)?.collect()
        }
        DumpFormat::Formatted => {
            let nx = header.dims[0];
            let width = header
                .columns
                .checked_mul(nx)
                .ok_or("THICKDISK slab length overflow")?;
            let mut slab = Vec::new();
            let mut points = Vec::new();
            for _ in 0..count / nx {
                read_real_vec(&mut body, width, &mut slab)
                    .map_err(|e| format!("THICKDISK grid: {e}"))?;
                points.extend(
                    slab.chunks_exact(header.columns)
                        .map(|row| <[f64; 6]>::try_from(&row[3..9]).unwrap()),
                );
            }
            points
        }
    };
    Ok(GridDump {
        header,
        coordinates,
    })
}
