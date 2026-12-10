//! The packed one-based IA/JA and IC/JC inputs used by DLSODES and DLSODIS.
use super::{SparseCorrector, SparsePattern, SparseSource};
use crate::odepack::ImplicitSparseSource;
use std::fmt;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SparseInputError {
    /// The first LIW bound the native driver can establish from the available
    /// prefix (IWORK(18)). A complete descriptor can reveal a larger bound.
    Short {
        supplied: usize,
        required: usize,
    },
    InvalidInput,
}
impl fmt::Display for SparseInputError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Short { supplied, required } => write!(
                f,
                "sparse IWORK has {supplied} words, at least {required} are required"
            ),
            Self::InvalidInput => {
                f.write_str("invalid sparse solver mode, dimension or column descriptor")
            }
        }
    }
}
impl std::error::Error for SparseInputError {}

fn require(work: &[i32], words: usize) -> Result<(), SparseInputError> {
    if work.len() < words {
        return Err(SparseInputError::Short {
            supplied: work.len(),
            required: words,
        });
    }
    Ok(())
}

fn read_columns<const N: usize>(
    work: &[i32],
    offset: &mut usize,
) -> Result<Vec<Vec<usize>>, SparseInputError> {
    let row_start = offset
        .checked_add(N + 1)
        .ok_or(SparseInputError::InvalidInput)?;
    require(work, row_start)?;
    let pointers = &work[*offset..row_start];
    if pointers[0] != 1 || pointers.windows(2).any(|p| p[1] < p[0]) {
        return Err(SparseInputError::InvalidInput);
    }
    let end = row_start
        .checked_add(pointers[N] as usize - 1)
        .ok_or(SparseInputError::InvalidInput)?;
    require(work, end)?;
    let indices = &work[row_start..end];
    let mut seen = vec![N; N];
    let mut columns = Vec::with_capacity(N);
    for (j, pair) in pointers.windows(2).enumerate() {
        let input = &indices[pair[0] as usize - 1..pair[1] as usize - 1];
        let mut rows = Vec::with_capacity(input.len());
        for &entry in input {
            if entry < 1 || entry as usize > N {
                return Err(SparseInputError::InvalidInput);
            }
            let i = entry as usize - 1;
            if seen[i] == j {
                return Err(SparseInputError::InvalidInput);
            }
            seen[i] = j;
            rows.push(i);
        }
        columns.push(rows);
    }
    *offset = end;
    Ok(columns)
}

impl SparseSource {
    /// Read the structure inputs for DLSODES from an original IWORK slice.
    /// MOSS is the hundreds digit of MF. SETH is the structure threshold.
    /// Functional and diagonal correctors ignore the optional structure words.
    pub fn from_iwork<const N: usize>(
        work: &[i32],
        moss: u8,
        corrector: SparseCorrector,
        threshold: f64,
    ) -> Result<Self, SparseInputError> {
        if N == 0 || N > i32::MAX as usize || moss > 2 || !threshold.is_finite() || threshold < 0. {
            return Err(SparseInputError::InvalidInput);
        }
        if moss == 0
            && matches!(
                corrector,
                SparseCorrector::Analytic | SparseCorrector::Numerical
            )
        {
            let mut offset = 30;
            let columns = read_columns::<N>(work, &mut offset)?;
            return Ok(Self::Supplied(
                SparsePattern::new(columns).map_err(|_| SparseInputError::InvalidInput)?,
            ));
        }
        require(work, 30)?;
        Ok(if moss == 1 {
            Self::Jacobian { threshold }
        } else {
            Self::Differences { threshold }
        })
    }
}

impl<const N: usize> ImplicitSparseSource<'_, N> {
    /// Read the mass and residual Jacobian descriptors for DLSODIS. MOSS=0
    /// reads both; 3 and 4 read the mass only; 1 and 2 discover both.
    pub fn from_iwork(work: &[i32], moss: u8) -> Result<Self, SparseInputError> {
        if N == 0 || N > i32::MAX as usize || moss > 4 {
            return Err(SparseInputError::InvalidInput);
        }
        let mut offset = 30;
        match moss {
            0 => Ok(Self::Supplied {
                mass: read_columns::<N>(work, &mut offset)?,
                jacobian: read_columns::<N>(work, &mut offset)?,
            }),
            3 | 4 => Ok(Self::Driver {
                mass: Some(read_columns::<N>(work, &mut offset)?),
            }),
            _ => {
                require(work, 30)?;
                Ok(Self::Driver { mass: None })
            }
        }
    }
}
