//! Four-byte Fortran sequential records. Supports both byte orders and chained subrecords.
use std::{borrow::Cow, io};

pub(super) struct Records<'a> {
    bytes: &'a [u8],
    little: bool,
}
pub(super) fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}
impl<'a> Records<'a> {
    /// A padded or split first record has no fixed marker. Try the shorter
    /// interpretation first, then verify the complete input in that order.
    pub fn detect<T>(bytes: &'a [u8], read: impl Fn(Self) -> io::Result<T>) -> io::Result<T> {
        let marker = *bytes
            .first_chunk::<4>()
            .ok_or_else(|| invalid("missing record marker"))?;
        let little =
            i32::from_le_bytes(marker).unsigned_abs() <= i32::from_be_bytes(marker).unsigned_abs();
        read(Self::with_endian(bytes, little))
            .or_else(|first| read(Self::with_endian(bytes, !little)).map_err(|_| first))
    }

    pub fn with_endian(bytes: &'a [u8], little: bool) -> Self {
        Self { bytes, little }
    }
    pub fn u32(&self, word: [u8; 4]) -> u32 {
        if self.little {
            u32::from_le_bytes(word)
        } else {
            u32::from_be_bytes(word)
        }
    }
    pub fn f64(&self, word: [u8; 8]) -> f64 {
        if self.little {
            f64::from_le_bytes(word)
        } else {
            f64::from_be_bytes(word)
        }
    }
    /// A sequential READ discards unused trailing values in the logical record.
    /// A negative leading or trailing marker links to the next or previous subrecord.
    pub fn logical_prefix(&mut self, size: usize) -> io::Result<Cow<'a, [u8]>> {
        let mut data = Vec::new();
        let mut previous = false;
        loop {
            let (marker, tail) = self
                .bytes
                .split_first_chunk::<4>()
                .ok_or_else(|| invalid("missing record marker"))?;
            let leading = self.u32(*marker) as i32;
            let length = leading.unsigned_abs() as usize;
            let (part, tail) = tail
                .split_at_checked(length)
                .ok_or_else(|| invalid("truncated subrecord"))?;
            let (marker, remaining) = tail
                .split_first_chunk::<4>()
                .ok_or_else(|| invalid("missing final record marker"))?;
            let trailing = self.u32(*marker) as i32;
            if trailing.unsigned_abs() != leading.unsigned_abs() || (trailing < 0) != previous {
                return Err(invalid("invalid subrecord trailer"));
            }
            self.bytes = remaining;
            if !previous && leading >= 0 {
                return part
                    .get(..size)
                    .map(Cow::Borrowed)
                    .ok_or_else(|| invalid("short logical record"));
            }
            let take = part.len().min(size - data.len());
            data.extend_from_slice(&part[..take]);
            if leading >= 0 {
                return if data.len() == size {
                    Ok(Cow::Owned(data))
                } else {
                    Err(invalid("short logical record"))
                };
            }
            previous = true;
        }
    }
}
