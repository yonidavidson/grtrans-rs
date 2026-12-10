//! DPREP and DPREPI storage diagnostics once the sparse structure is known.
use super::{odrv, OrderingError, SparseCorrector, SparsePattern, YaleDriver};
use crate::odepack::SolverError;

/// Native IPPER and LREQ for the matrix workspace alone. LREQ is the length
/// reported at the stage reached with this capacity, in double-precision words.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SparsePreprocessStorage {
    pub flag: i32,
    pub matrix_words: usize,
}

// IAN starts at integer word 5. JAN begins at 6 + n, and must have
// space for at least n entries even before the first callback.
pub(super) fn short_structure(
    words: usize,
    reserved: usize,
    n: usize,
    entries: usize,
) -> Option<SparsePreprocessStorage> {
    let available = (2 * words).saturating_sub(reserved);
    (5 + n + n.max(entries) > available).then_some(SparsePreprocessStorage {
        flag: -1,
        matrix_words: (words + 1).max(2 + n),
    })
}

impl SparsePattern {
    /// DLSODIS uses the union of its mass and residual Jacobian structures,
    /// including columns whose diagonal is absent.
    pub fn from_implicit_columns(columns: Vec<Vec<usize>>) -> Result<Self, SolverError> {
        Self::from_columns(columns, false)
    }

    /// CNTNZU: number of nonzeros in the strict upper triangle of A + Aᵀ.
    pub fn symmetric_upper_nonzeros(&self) -> usize {
        self.columns
            .iter()
            .enumerate()
            .map(|(j, rows)| {
                rows.iter()
                    .filter(|&&i| i > j || (i < j && !self.columns[i].contains(&j)))
                    .count()
            })
            .sum()
    }

    /// DPREP capacity check for a DLSODES chord matrix, after discovery.
    pub fn dprep_storage(
        &self,
        words: usize,
        corrector: SparseCorrector,
    ) -> Result<SparsePreprocessStorage, SolverError> {
        self.preprocess_storage(words, corrector, 0)
    }

    /// DPREPI capacity check for a DLSODIS mass/Jacobian union. MOSS=0
    /// reserves an integer scratch vector. Modes 1 and 2 reserve a real vector.
    pub fn dprepi_storage(
        &self,
        words: usize,
        corrector: SparseCorrector,
        moss: u8,
    ) -> Result<SparsePreprocessStorage, SolverError> {
        let n = self.columns.len();
        let reserved = match moss {
            0 => n,
            1 | 2 => 2 * n,
            3 | 4 => 0,
            _ => return Err(SolverError::InvalidInput),
        };
        self.preprocess_storage(words, corrector, reserved)
    }

    fn preprocess_storage(
        &self,
        words: usize,
        corrector: SparseCorrector,
        reserved: usize,
    ) -> Result<SparsePreprocessStorage, SolverError> {
        if words > i32::MAX as usize / 2
            || !matches!(
                corrector,
                SparseCorrector::Analytic | SparseCorrector::Numerical
            )
        {
            return Err(SolverError::InvalidInput);
        }
        let report = |flag, matrix_words| Ok(SparsePreprocessStorage { flag, matrix_words });
        let n = self.columns.len();
        let nnz = self.nonzeros();
        let available = (2 * words).saturating_sub(reserved);
        // One-based index of the first JAN entry, after IAN(1:N+1).
        let jan = 6 + n;
        if let Some(short) = short_structure(words, reserved, n, nnz) {
            return Ok(short);
        }
        let groups = if corrector == SparseCorrector::Numerical {
            let scratch_end = jan + nnz + 4 * n;
            if scratch_end > available {
                return report(-2, scratch_end.div_ceil(2));
            }
            n + self.groups.len() + 1
        } else {
            0
        };
        let integer_scratch = jan + nnz + groups + 2 * n;
        let real_prefix = (integer_scratch - 2) / 2 + 1;
        let mut rows: Vec<Vec<_>> = self
            .columns
            .iter()
            .map(|column| column.iter().map(|&i| (i, 0.)).collect())
            .collect();
        let mut order: Vec<_> = (0..n).collect();
        let mut inverse = vec![0; n];
        let ordering_space = (available + 1).saturating_sub(integer_scratch);
        if words < real_prefix
            || odrv(&mut rows, &mut order, &mut inverse, ordering_space, 1).is_err()
        {
            let edges = self.symmetric_upper_nonzeros();
            return report(-3, real_prefix + (3 * n + 4 * edges).div_ceil(2));
        }
        let factor_prefix = real_prefix + nnz;
        let minimum = factor_prefix + (6 * n).max(5 * n + nnz) + 3;
        if words < minimum {
            return report(-5, minimum);
        }
        let mut yale = YaleDriver::new(&order, &order).map_err(|_| SolverError::InvalidInput)?;
        let flag = match yale.run(5, &mut rows, &[], words - factor_prefix) {
            Ok(_) => 0,
            Err(OrderingError::NativeFlag(flag)) if flag == 10 * n + 1 => -5,
            Err(OrderingError::NativeFlag(_)) => return report(-6, words),
            Err(_) => return Err(SolverError::InvalidInput),
        };
        let used = usize::try_from(words as i64 - yale.excess().ok_or(SolverError::InvalidInput)?)
            .map_err(|_| SolverError::InvalidInput)?;
        report(flag, used + usize::from(flag == 0 && nnz == n))
    }
}
