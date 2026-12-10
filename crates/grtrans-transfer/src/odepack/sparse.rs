//! Sparse column grouping, minimum-degree ordering and Yale LDU solves.
mod driver;
mod order;
pub(super) use driver::SparseState;
pub use driver::{dlsodes, SparseCorrector, SparseSource, SparseStats};
pub use order::{odrv, OrderingError};
use std::collections::BTreeSet;
use std::sync::Arc;

/// Zero-based rows per Jacobian column. The constructor inserts any missing
/// diagonal, as required by ODEPACK, and preserves supplied entry order.
#[derive(Clone, Debug)]
pub struct SparsePattern {
    columns: Vec<Vec<usize>>,
    groups: Vec<Vec<usize>>,
}
impl SparsePattern {
    pub fn new(columns: Vec<Vec<usize>>) -> Result<Self, super::SolverError> {
        Self::from_columns(columns, true)
    }
    pub(super) fn from_columns(
        mut columns: Vec<Vec<usize>>,
        add_diagonal: bool,
    ) -> Result<Self, super::SolverError> {
        let n = columns.len();
        if n == 0 {
            return Err(super::SolverError::InvalidInput);
        }
        let mut seen = vec![usize::MAX; n];
        for (j, rows) in columns.iter_mut().enumerate() {
            for &i in rows.iter() {
                if i >= n || seen[i] == j {
                    return Err(super::SolverError::InvalidInput);
                }
                seen[i] = j;
            }
            if add_diagonal && seen[j] != j {
                rows.push(j);
            }
        }
        // JGROUP. Scan columns in their original order on each pass.
        let mut groups = Vec::new();
        let mut assigned = vec![false; n];
        let mut remaining = n;
        while remaining != 0 {
            let mut occupied = vec![false; n];
            let mut group = Vec::new();
            for (j, rows) in columns.iter().enumerate() {
                if assigned[j] || rows.iter().any(|&i| occupied[i]) {
                    continue;
                }
                for &i in rows {
                    occupied[i] = true;
                }
                assigned[j] = true;
                group.push(j);
                remaining -= 1;
            }
            groups.push(group);
        }
        Ok(Self { columns, groups })
    }
    pub fn columns(&self) -> &[Vec<usize>] {
        &self.columns
    }
    pub fn groups(&self) -> &[Vec<usize>] {
        &self.groups
    }
    pub fn nonzeros(&self) -> usize {
        self.columns.iter().map(Vec::len).sum()
    }

    /// Analyze the structure once for any number of numeric factorizations.
    pub fn analyze(&self) -> SparseAnalysis {
        let n = self.columns.len();
        let order = order::minimum_degree(&self.columns);
        let mut inverse = vec![0; n];
        for (i, &v) in order.iter().enumerate() {
            inverse[v] = i;
        }
        let mut offsets = vec![0; n + 1];
        for i in 0..n {
            offsets[i + 1] = offsets[i] + self.columns[i].len();
        }
        let mut upper: Vec<Vec<usize>> = Vec::with_capacity(n);
        let mut lower = Vec::with_capacity(n);
        let mut entries = Vec::with_capacity(n);
        // ODEPACK passes its CSC Jacobian as the Yale solver's row matrix.
        // Work on the transpose so both arithmetic and fill counts agree.
        for (k, &col) in order.iter().enumerate() {
            let source: Vec<_> = self.columns[col]
                .iter()
                .enumerate()
                .map(|(i, &row)| (inverse[row], offsets[col] + i))
                .collect();
            let mut pattern: BTreeSet<_> = source.iter().map(|&(i, _)| i).collect();
            let mut below = Vec::new();
            while let Some(&j) = pattern.first() {
                if j >= k {
                    break;
                }
                pattern.pop_first();
                below.push(j);
                pattern.extend(upper[j].iter().copied());
            }
            pattern.remove(&k);
            upper.push(pattern.into_iter().collect());
            lower.push(below);
            entries.push(source);
        }
        SparseAnalysis(Arc::new(Structure {
            order,
            entries,
            lower,
            upper,
            nnz: offsets[n],
        }))
    }
}

#[derive(Debug)]
struct Structure {
    order: Vec<usize>,
    entries: Vec<Vec<(usize, usize)>>,
    lower: Vec<Vec<usize>>,
    upper: Vec<Vec<usize>>,
    nnz: usize,
}
#[derive(Clone, Debug)]
pub struct SparseAnalysis(Arc<Structure>);
impl SparseAnalysis {
    pub fn permutation(&self) -> &[usize] {
        &self.0.order
    }
    /// Strict lower and upper fill counts of the original matrix (NZL, NZU).
    pub fn factor_nonzeros(&self) -> (usize, usize) {
        (
            self.0.upper.iter().map(Vec::len).sum(),
            self.0.lower.iter().map(Vec::len).sum(),
        )
    }
    /// Values follow the columns and rows returned by SparsePattern::columns.
    pub fn factor(&self, values: &[f64]) -> Result<SparseLu, super::SolverError> {
        let shape = &self.0;
        if values.len() != shape.nnz {
            return Err(super::SolverError::InvalidInput);
        }
        let n = shape.order.len();
        let mut row = vec![0.; n];
        let mut diagonal = Vec::with_capacity(n);
        let mut upper: Vec<Vec<f64>> = Vec::with_capacity(n);
        let mut lower_columns: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for k in 0..n {
            row[k] = 0.;
            for &j in shape.lower[k].iter().chain(&shape.upper[k]) {
                row[j] = 0.;
            }
            for &(j, pos) in &shape.entries[k] {
                row[j] = values[pos];
            }
            for &j in &shape.lower[k] {
                let coefficient = row[j];
                lower_columns[j].push((k, coefficient));
                for (&col, &v) in shape.upper[j].iter().zip(&upper[j]) {
                    row[col] -= coefficient * v;
                }
            }
            if row[k] == 0. || !row[k].is_finite() {
                return Err(super::SolverError::SingularMatrix);
            }
            let inverse = 1. / row[k];
            diagonal.push(inverse);
            upper.push(shape.upper[k].iter().map(|&j| row[j] * inverse).collect());
        }
        Ok(SparseLu {
            shape: self.clone(),
            lower_columns,
            diagonal,
            upper,
        })
    }
}
#[derive(Clone, Debug)]
pub struct SparseLu {
    shape: SparseAnalysis,
    lower_columns: Vec<Vec<(usize, f64)>>,
    diagonal: Vec<f64>,
    upper: Vec<Vec<f64>>,
}
impl SparseLu {
    /// Solve A x = b, corresponding to CDRV path 4 on ODEPACK's storage.
    pub fn solve(&self, b: &mut [f64]) -> Result<(), super::SolverError> {
        self.substitute(b, false)
    }
    /// Solve Aᵀ x = b with the same factors (CDRV path 3).
    pub fn solve_transposed(&self, b: &mut [f64]) -> Result<(), super::SolverError> {
        self.substitute(b, true)
    }
    fn substitute(&self, b: &mut [f64], transposed: bool) -> Result<(), super::SolverError> {
        let shape = &self.shape.0;
        let n = shape.order.len();
        if b.len() != n {
            return Err(super::SolverError::InvalidInput);
        }
        let mut x: Vec<_> = shape.order.iter().map(|&j| b[j]).collect();
        if transposed {
            for k in 0..n {
                x[k] *= self.diagonal[k];
                let value = x[k];
                for &(row, coef) in &self.lower_columns[k] {
                    x[row] -= value * coef;
                }
            }
            for k in (0..n).rev() {
                let mut sum = -x[k];
                for (&j, &v) in shape.upper[k].iter().zip(&self.upper[k]) {
                    sum += v * x[j];
                }
                x[k] = -sum;
            }
        } else {
            for k in 0..n {
                let value = x[k];
                for (&j, &v) in shape.upper[k].iter().zip(&self.upper[k]) {
                    x[j] -= value * v;
                }
            }
            for k in (0..n).rev() {
                let mut sum = -x[k];
                for &(j, v) in &self.lower_columns[k] {
                    sum += v * x[j];
                }
                x[k] = -sum * self.diagonal[k];
            }
        }
        for (&j, v) in shape.order.iter().zip(x) {
            b[j] = v;
        }
        Ok(())
    }
}
