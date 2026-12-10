//! Four-byte Fortran sequential records. The first record size identifies byte order.
use std::io;

pub(super) struct Records<'a> {
    bytes: &'a [u8],
    little: bool,
}
pub(super) fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}
impl<'a> Records<'a> {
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
        Ok(Self { bytes, little })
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
