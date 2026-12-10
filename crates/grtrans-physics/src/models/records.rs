//! Four-byte Fortran sequential records. The first record size identifies byte order.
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
    pub fn new(bytes: &'a [u8], first: u32) -> io::Result<Self> {
        let marker = bytes
            .first_chunk::<4>()
            .ok_or_else(|| invalid("missing record marker"))?;
        let little = if *marker == first.to_le_bytes() {
            true
        } else if *marker == first.to_be_bytes() {
            false
        } else {
            return Err(invalid("unexpected first record length"));
        };
        Ok(Self::with_endian(bytes, little))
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
    pub fn record(&mut self, size: usize) -> io::Result<&'a [u8]> {
        let (marker, tail) = self
            .bytes
            .split_first_chunk::<4>()
            .ok_or_else(|| invalid("missing record marker"))?;
        if self.u32(*marker) as usize != size {
            return Err(invalid("unexpected record length"));
        }
        let (payload, tail) = tail
            .split_at_checked(size)
            .ok_or_else(|| invalid("truncated record"))?;
        let (end, remaining) = tail
            .split_first_chunk::<4>()
            .ok_or_else(|| invalid("missing final record marker"))?;
        if end != marker {
            return Err(invalid("record markers disagree"));
        }
        self.bytes = remaining;
        Ok(payload)
    }
}
