//! ODEPACK's packed sparse workspace after successful matrix preprocessing.
use super::{nsfc, order::inverse_permutation, SparseAnalysis, SparsePattern};
use crate::odepack::SolverError;

/// Successful sparse driver outputs in the native double-precision layout.
/// All offsets, column pointers and row indices are one-based. The history
/// starts in RWORK. The two structure arrays start in the integer view of
/// RWORK(21). One double-precision word holds two native integers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SparseWorkspace {
    pub real_words: usize,
    pub integer_words: usize,
    pub history_offset: usize,
    /// Present for analytical and numerical chord iteration.
    pub structure: Option<SparseStructure>,
}

/// IAN and JAN after the native symbolic factorization.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SparseStructure {
    pub column_pointers_offset: usize,
    pub row_indices_offset: usize,
    pub column_pointers: Vec<usize>,
    pub row_indices: Vec<usize>,
}

impl SparsePattern {
    pub(in crate::odepack) fn workspace(
        &self,
        analysis: &SparseAnalysis,
        analytic: bool,
        integer_words: usize,
        history_words: usize,
    ) -> Result<SparseWorkspace, SolverError> {
        let n = self.columns.len();
        let nnz = self.nonzeros();
        let order = analysis.permutation();
        let inverse = inverse_permutation(order, n).ok_or(SolverError::InvalidInput)?;
        let mut columns = self.columns.clone();
        // Yale CDRV calls NROC only for a nonidentity column permutation.
        if order.iter().copied().ne(0..n) {
            for rows in &mut columns {
                rows.sort_unstable_by_key(|&row| inverse[row]);
            }
        }
        let (l, u) = nsfc(&columns, order, &inverse, usize::MAX, usize::MAX)
            .map_err(|_| SolverError::SingularMatrix)?;
        let column_pointers_offset = 5;
        let row_indices_offset = column_pointers_offset + n + 1;
        let grouping_words = if analytic {
            0
        } else {
            n + self.groups.len() + 1
        };
        let integer_scratch = row_indices_offset + nnz + grouping_words + 2 * n;
        let real_scratch = (integer_scratch - 2) / 2 + 2;
        let matrix_words =
            (real_scratch - 1 + nnz + l.factor_storage_words(&u) + usize::from(nnz == n))
                .max(4 * n + if analytic { 10 * n / 2 } else { 11 * n / 2 });
        let history_offset = 21 + matrix_words;
        let mut column_pointers = Vec::with_capacity(n + 1);
        let mut row_indices = Vec::with_capacity(nnz);
        for rows in columns {
            column_pointers.push(row_indices.len() + 1);
            row_indices.extend(rows.into_iter().map(|i| i + 1));
        }
        column_pointers.push(nnz + 1);
        Ok(SparseWorkspace {
            real_words: history_offset - 1 + history_words + 3 * n,
            integer_words,
            history_offset,
            structure: Some(SparseStructure {
                column_pointers_offset,
                row_indices_offset,
                column_pointers,
                row_indices,
            }),
        })
    }
}
