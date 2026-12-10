//! Public and extended HARMPI simulation header formats.
use grtrans_core::formatted::read_real_prefix;
use std::io::{self, BufRead, Read};

/// Metadata from the original list-directed header. `fields` follows file order
/// and retains the variable-length optional tail, including BL3 mapping parameters.
#[derive(Clone, Debug)]
pub struct DumpHeader {
    pub fields: Vec<f64>,
    pub time: f64,
    pub tile_size: [i32; 3],
    pub dimensions: [i32; 3],
    pub ghost_cells: [i32; 3],
    pub start: [f64; 3],
    pub spacing: [f64; 3],
    pub spin: f32,
    pub gamma: f64,
    pub radial_bounds: [f64; 2],
    pub slope: f64,
    pub radial_offset: f64,
    pub primitive_count: i32,
    pub total_entropy_flag: i32,
    pub heating_flag: i32,
    pub conduction_flag: i32,
    /// The coordinate selector is unassigned in some short extended headers.
    pub coordinate_system: Option<f64>,
    pub small_dump: bool,
    pub columns: usize,
}

impl DumpHeader {
    pub fn read(reader: &mut impl BufRead) -> io::Result<Self> {
        let invalid = |message| io::Error::new(io::ErrorKind::InvalidData, message);
        let mut values = [f64::NAN; 200];
        let mut used = 0;
        // A header can also be the first record of a binary dump. Avoid
        // decoding or scanning the rest of the snapshot as UTF-8 text.
        let mut line = Vec::new();
        while used < values.len() {
            line.clear();
            if reader.take(65536).read_until(b'\n', &mut line)? == 0 {
                break;
            }
            if used >= 37
                && line
                    .iter()
                    .any(|b| !b.is_ascii_graphic() && !b.is_ascii_whitespace())
            {
                break;
            }
            if line.len() == 65536 {
                return Err(invalid("HARMPI header record too long"));
            }
            let consumed = read_real_prefix(&mut &line[..], &mut values[used..])?;
            used += consumed;
            if line.split(|&b| b == b'!').next().unwrap().contains(&b'/') {
                break;
            }
        }
        let h = &values[..used];
        if used < 37 || h.iter().any(|v| !v.is_finite()) {
            return Err(invalid("HARMPI requires a valid simulation header"));
        }
        let public = used == 46;
        // The source tests n < nhead before reading each optional group.
        // Partial groups would read unassigned fields in the Fortran array.
        if !public && (matches!(used, 39..=41 | 45..=59)) {
            return Err(invalid("incomplete HARMPI optional header group"));
        }
        let flags = public || used >= 42;
        let primitive_count = if flags { h[37] as i32 } else { -1 };
        let total_entropy_flag = if flags { h[38] as i32 } else { -1 };
        let (heating_flag, conduction_flag) = if !public && flags {
            (h[39] as i32, h[40] as i32)
        } else {
            (-1, -1)
        };
        let heated = heating_flag == 1 || conduction_flag == 1;
        let small_dump = !public && used >= 69 && h[67] as i32 == 1;
        let columns = if small_dump {
            i64::from(primitive_count) + if heated { 3 } else { 0 }
        } else if heated {
            39 + i64::from(primitive_count)
        } else {
            42
        };
        if !(8..=4096).contains(&columns) {
            return Err(invalid("invalid HARMPI column layout"));
        }
        let ints = |start: usize| std::array::from_fn(|i| h[start + i] as i32);
        Ok(Self {
            fields: h.to_vec(),
            time: h[0],
            tile_size: ints(1),
            dimensions: ints(4),
            ghost_cells: ints(7),
            start: h[10..13].try_into().unwrap(),
            spacing: h[13..16].try_into().unwrap(),
            spin: h[18] as f32,
            gamma: h[19],
            radial_bounds: [h[33], h[34]],
            slope: h[35],
            radial_offset: h[36],
            primitive_count,
            total_entropy_flag,
            heating_flag,
            conduction_flag,
            coordinate_system: if public {
                Some(h[44])
            } else {
                (used >= 62).then(|| h[60])
            },
            small_dump,
            columns: columns as usize,
        })
    }
}
