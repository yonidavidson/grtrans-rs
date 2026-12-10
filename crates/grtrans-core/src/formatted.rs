//! Fortran list-directed real records shared by ray and simulation readers.
use std::io::{self, BufRead};

fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

/// Read one list, continuing onto following lines until the destination is full.
pub fn read_real_record(
    reader: &mut impl BufRead,
    values: &mut [f64],
    retain_omitted: bool,
) -> io::Result<()> {
    read_values(
        reader,
        values.len(),
        retain_omitted,
        false,
        |range, value| {
            values[range].fill(value);
            Ok(())
        },
    )
    .map(|_| ())
}

/// Read up to the supplied capacity, returning the number of fields assigned
/// or skipped. EOF may end a shorter header, as in a READ with IOSTAT.
pub fn read_real_prefix(reader: &mut impl BufRead, values: &mut [f64]) -> io::Result<usize> {
    read_values(reader, values.len(), true, true, |range, value| {
        values[range].fill(value);
        Ok(())
    })
}

/// Read a required list of known length, growing the buffer as fields arrive.
/// An incomplete record is an error even when it ends at EOF.
pub fn read_real_vec(
    reader: &mut impl BufRead,
    count: usize,
    values: &mut Vec<f64>,
) -> io::Result<()> {
    values.clear();
    read_values(reader, count, false, false, |range, value| {
        values.try_reserve(range.len()).map_err(io::Error::other)?;
        values.resize(range.end, value);
        Ok(())
    })
    .map(|_| ())
}

fn read_values(
    reader: &mut impl BufRead,
    length: usize,
    retain_omitted: bool,
    allow_eof: bool,
    mut assign: impl FnMut(std::ops::Range<usize>, f64) -> io::Result<()>,
) -> io::Result<usize> {
    let mut filled = 0;
    let mut line = String::new();
    while filled < length {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            if allow_eof {
                return Ok(filled);
            }
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "incomplete real record",
            ));
        }
        let fields = line.split('!').next().unwrap();
        let (fields, terminated) = fields
            .split_once('/')
            .map_or((fields, false), |(a, _)| (a, true));
        let mut groups = fields.split(',').peekable();
        while let Some(group) = groups.next() {
            let omitted = group.trim().is_empty() && groups.peek().is_some();
            let tokens = group.split_whitespace().chain(omitted.then_some(""));
            for field in tokens {
                let (count, number) = if let Some((count, number)) = field.split_once('*') {
                    let count = count
                        .parse::<usize>()
                        .ok()
                        .filter(|&n| n > 0)
                        .ok_or_else(|| invalid("invalid repetition count in real record"))?;
                    (count, number)
                } else {
                    (1, field)
                };
                let end = filled + count.min(length - filled);
                if number.is_empty() {
                    if !retain_omitted {
                        return Err(invalid("undefined initial real field"));
                    }
                } else {
                    let normalized = number.replace(['D', 'd'], "e");
                    let value = normalized
                        .parse::<f64>()
                        .or_else(|_| {
                            // List-directed exponents can omit the exponent letter, e.g. 1.5-3.
                            let offset = normalized
                                .char_indices()
                                .skip(1)
                                .find_map(|(i, c)| matches!(c, '-' | '+').then_some(i));
                            let mut text = normalized.clone();
                            if let Some(i) = offset {
                                text.insert(i, 'e');
                            }
                            text.parse::<f64>()
                        })
                        .map_err(|_| invalid("invalid number in real record"))?;
                    assign(filled..end, value)?;
                }
                filled = end;
                if filled == length {
                    return Ok(filled);
                }
            }
        }
        if terminated {
            if !retain_omitted {
                return Err(invalid("undefined initial real field"));
            }
            break;
        }
    }
    Ok(filled)
}
