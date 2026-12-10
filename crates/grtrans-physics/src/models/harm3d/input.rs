//! The two 35-column HARM3D layouts use different coordinate and vector offsets.
use super::invalid;
use grtrans_core::constants::PI;
use grtrans_core::formatted::read_real_record;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek};

pub(super) struct Cell {
    pub coordinates: [f32; 3],
    pub radius: f32,
    pub theta: f32,
    pub density: f64,
    pub energy: f64,
    pub velocity: [f64; 4],
    pub field: [f64; 4],
}

pub(super) enum Input {
    Binary(BufReader<File>),
    Formatted {
        reader: BufReader<File>,
        slab: Vec<f64>,
    },
}

impl Input {
    pub fn open(prefix: &str, cells: usize, nz: usize) -> io::Result<(Self, Option<f64>)> {
        let binary = format!("{prefix}.bin");
        match File::open(&binary) {
            Ok(file) => {
                let mut reader = BufReader::new(file);
                let mut line = Vec::new();
                reader.by_ref().take(65536).read_until(b'\n', &mut line)?;
                if line.last() != Some(&b'\n') {
                    return Err(invalid("missing binary snapshot header"));
                }
                let size = reader.get_ref().metadata()?.len();
                let offset = reader.stream_position()?;
                let expected = cells
                    .checked_mul(35 * 4)
                    .ok_or_else(|| invalid("snapshot size overflow"))?;
                if size.checked_sub(offset) != Some(expected as u64) {
                    return Err(invalid(&format!(
                        "{binary}: expected {cells} cells of 35 float32 values"
                    )));
                }
                let time = std::str::from_utf8(&line)
                    .ok()
                    .and_then(|s| {
                        s.split(|c: char| c.is_whitespace() || c == ',')
                            .find(|v| !v.is_empty())
                    })
                    .and_then(|s| s.replace(['D', 'd'], "e").parse::<f64>().ok())
                    .filter(|t| t.is_finite());
                Ok((Self::Binary(reader), time))
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                let mut reader = BufReader::new(File::open(prefix)?);
                let mut header = [0.; 15];
                read_real_record(&mut reader, &mut header, false)?;
                if !header[0].is_finite() {
                    return Err(invalid("nonfinite formatted snapshot time"));
                }
                let n = nz
                    .checked_mul(35)
                    .ok_or_else(|| invalid("formatted slab size overflow"))?;
                // An ordered azimuth axis requires distinct coordinate fields in each
                // slab. Reject impossible dimensions before allocating from a text header.
                if reader.get_ref().metadata()?.len() < cells as u64 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "incomplete real record in formatted HARM3D dump",
                    ));
                }
                let mut slab = Vec::new();
                slab.try_reserve_exact(n).map_err(io::Error::other)?;
                slab.resize(n, 0.);
                Ok((Self::Formatted { reader, slab }, Some(header[0])))
            }
            Err(e) => Err(e),
        }
    }

    pub fn begin_slab(&mut self) -> io::Result<()> {
        if let Self::Formatted { reader, slab } = self {
            read_real_record(reader, slab, false)?;
        }
        Ok(())
    }

    pub fn cell(&mut self, k: usize) -> io::Result<Cell> {
        Ok(match self {
            Self::Binary(reader) => {
                let mut bytes = [0u8; 140];
                reader.read_exact(&mut bytes)?;
                let words = bytes.as_chunks::<4>().0;
                let col = |i: usize| f32::from_le_bytes(words[i]);
                let coordinates = [col(3), col(4), col(5)];
                Cell {
                    coordinates,
                    radius: coordinates[0].exp(),
                    theta: (f64::from(coordinates[1]) * PI) as f32,
                    density: col(9).into(),
                    energy: col(10).into(),
                    velocity: std::array::from_fn(|i| col(18 + i).into()),
                    field: std::array::from_fn(|i| col(26 + i).into()),
                }
            }
            Self::Formatted { slab, .. } => {
                let row = &slab[k * 35..(k + 1) * 35];
                Cell {
                    coordinates: std::array::from_fn(|i| row[i] as f32),
                    radius: row[3] as f32,
                    theta: row[4] as f32,
                    density: row[9],
                    energy: row[10],
                    velocity: row[19..23].try_into().unwrap(),
                    field: row[27..31].try_into().unwrap(),
                }
            }
        })
    }
}
