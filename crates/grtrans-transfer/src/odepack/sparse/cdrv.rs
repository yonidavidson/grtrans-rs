//! Stateful Yale CDRV on row-oriented sparse matrices.
use super::{
    nroc, nsfc, order::inverse_permutation, OrderingError, SparseAnalysis, SparseLu, Structure,
    YaleIndices,
};
use std::sync::Arc;

struct Symbolic {
    input: Vec<Vec<usize>>,
    analysis: SparseAnalysis,
    factor_words: i64,
    upper_values: i64,
}

impl YaleIndices {
    /// Real words used by CDRV after symbolic preprocessing, including the
    /// compressed JL/JU index lists, numeric factors and two solve vectors.
    pub(super) fn factor_storage_words(&self, upper: &Self) -> usize {
        let n = self.starts.len();
        (6 * n + 3 + self.indices.len() + upper.indices.len()) / 2 + self.pointers[n] - 1
            + upper.pointers[n]
            - 1
            + 3 * n
    }

    fn segment(&self, pivot: usize) -> &[usize] {
        let count = self.pointers[pivot + 1] - self.pointers[pivot];
        if count == 0 {
            return &[];
        }
        let start = self.starts[pivot] - 1;
        &self.indices[start..start + count]
    }
}

/// Standalone CDRV session. The constructor takes the pivot order on each axis
/// (zero-based). Workspace limits count double-precision words, each holding
/// two Fortran integers. Use the same workspace size when reusing factors.
pub struct YaleDriver {
    row_order: Vec<usize>,
    column_order: Vec<usize>,
    inverse_columns: Vec<usize>,
    symbolic: Option<Symbolic>,
    numeric: Option<SparseLu>,
    excess: Option<i64>,
}

impl YaleDriver {
    pub fn new(row_order: &[usize], column_order: &[usize]) -> Result<Self, OrderingError> {
        let n = row_order.len();
        if n == 0 || n > i32::MAX as usize {
            return Err(OrderingError::InvalidStructure);
        }
        inverse_permutation(row_order, n).ok_or(OrderingError::InvalidPermutation)?;
        let inverse_columns =
            inverse_permutation(column_order, n).ok_or(OrderingError::InvalidPermutation)?;
        Ok(Self {
            row_order: row_order.to_vec(),
            column_order: column_order.to_vec(),
            inverse_columns,
            symbolic: None,
            numeric: None,
            excess: None,
        })
    }

    /// Most recently assigned ESP, including negative values after insufficient storage.
    pub fn excess(&self) -> Option<i64> {
        self.excess
    }

    /// Paths 1 and 2 solve and (re)factor. Path 3 solves another right-hand
    /// side, path 4 solves the transpose and path 5 only analyzes the structure.
    /// As in CDRV, paths 1 and 5 reorder matrix entries when columns are permuted.
    /// The result is None for path 5. Invalid native workspace reuse is rejected.
    pub fn run(
        &mut self,
        path: i32,
        rows: &mut [Vec<(usize, f64)>],
        rhs: &[f64],
        workspace: usize,
    ) -> Result<Option<Vec<f64>>, OrderingError> {
        let n = self.row_order.len();
        if !(1..=5).contains(&path) {
            return Err(OrderingError::NativeFlag(11 * n + 1));
        }
        if rows.len() != n || (path != 5 && rhs.len() != n) || workspace > i32::MAX as usize {
            return Err(OrderingError::InvalidStructure);
        }
        let words = workspace as i64;
        if path == 1 || path == 5 {
            self.symbolic = None;
            self.numeric = None;
            self.analyze(rows, words)?;
        }
        let shape = self
            .symbolic
            .as_ref()
            .ok_or(OrderingError::InvalidStructure)?;
        let excess = words - shape.factor_words;
        let upper_capacity = excess + shape.upper_values;
        self.excess = Some(excess);
        if path == 5 {
            return Ok(None);
        }
        if matches!(path, 3 | 4) && excess < 0 {
            return Err(OrderingError::InvalidStructure);
        }
        if path <= 2 {
            self.numeric = None;
            if upper_capacity < 0 {
                return Err(OrderingError::NativeFlag(10 * n + 1));
            }
            if excess < 0 {
                return Err(OrderingError::NativeFlag(7 * n + 1));
            }
            if rows
                .iter()
                .zip(&shape.input)
                .any(|(row, original)| row.iter().map(|&(j, _)| j).ne(original.iter().copied()))
            {
                return Err(OrderingError::InvalidStructure);
            }
            let values: Vec<_> = rows.iter().flatten().map(|&(_, v)| v).collect();
            self.numeric = Some(
                shape
                    .analysis
                    .factor_values(&values)
                    .map_err(|k| OrderingError::NativeFlag(8 * n + k + 1))?,
            );
        }
        let factors = self
            .numeric
            .as_ref()
            .ok_or(OrderingError::InvalidStructure)?;
        let mut x = rhs.to_vec();
        // The existing ODEPACK numeric kernel views the row matrix as CSC of its transpose.
        if path == 4 {
            factors.solve(&mut x)
        } else {
            factors.solve_transposed(&mut x)
        }
        .map_err(|_| OrderingError::InvalidStructure)?;
        Ok(Some(x))
    }

    fn analyze(&mut self, rows: &mut [Vec<(usize, f64)>], words: i64) -> Result<(), OrderingError> {
        let n = rows.len();
        // IL, IJL, IU, IJU and two list heads precede JL. The transient
        // symbolic workspace also reserves Q and five n-word work vectors.
        let jl = 6 * n as i64 + 3;
        let available = 2 * words + 1 - jl - (6 * n as i64 + 1);
        let jlmax = available / 2;
        self.excess = Some(jlmax);
        if jlmax <= 0 {
            return Err(OrderingError::NativeFlag(10 * n + 1));
        }
        if self.column_order.iter().copied().ne(0..n) {
            nroc(rows, &self.inverse_columns)?;
        }
        let input: Vec<Vec<_>> = rows
            .iter()
            .map(|r| r.iter().map(|&(j, _)| j).collect())
            .collect();
        let (l, u) = nsfc(
            &input,
            &self.row_order,
            &self.inverse_columns,
            jlmax as usize,
            (available - jlmax) as usize,
        )?;
        let factor_words = l.factor_storage_words(&u) as i64;
        let upper_values = (u.pointers[n] - 1) as i64;
        let mut lower = vec![Vec::new(); n];
        let mut upper = Vec::with_capacity(n);
        for k in 0..n {
            for &i in l.segment(k) {
                lower[i - 1].push(k);
            }
            upper.push(u.segment(k).iter().map(|&i| i - 1).collect());
        }
        let mut count = 0;
        let offsets: Vec<_> = input
            .iter()
            .map(|row| {
                let first = count;
                count += row.len();
                first
            })
            .collect();
        let entries = self
            .row_order
            .iter()
            .map(|&r| {
                input[r]
                    .iter()
                    .enumerate()
                    .map(|(i, &j)| (self.inverse_columns[j], offsets[r] + i))
                    .collect()
            })
            .collect();
        let analysis = SparseAnalysis(Arc::new(Structure {
            rows: self.column_order.clone(),
            columns: self.row_order.clone(),
            entries,
            lower,
            upper,
            nnz: count,
        }));
        self.symbolic = Some(Symbolic {
            input,
            analysis,
            factor_words,
            upper_values,
        });
        Ok(())
    }
}
