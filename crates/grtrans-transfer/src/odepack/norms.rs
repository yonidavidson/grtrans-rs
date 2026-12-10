//! ODEPACK error weights and weighted vector and matrix norms.
use super::linpack::{check_matrix, MatrixError};

/// DEWSET. Each tolerance slice may contain one scalar or one value per equation.
/// Returns the weights before the solver takes their reciprocals.
///
/// # Panics
/// If any output or tolerance dimension does not match the state.
pub fn dewset(y: &[f64], rtol: &[f64], atol: &[f64], out: &mut [f64]) {
    assert_eq!(out.len(), y.len());
    assert!(rtol.len() == 1 || rtol.len() == y.len());
    assert!(atol.len() == 1 || atol.len() == y.len());
    for (i, (&v, w)) in y.iter().zip(out).enumerate() {
        let r = rtol[if rtol.len() == 1 { 0 } else { i }];
        let a = atol[if atol.len() == 1 { 0 } else { i }];
        *w = r * v.abs() + a;
    }
}

/// DVNORM. Weighted root-mean-square vector norm. Both slices must have equal length.
pub fn dvnorm(v: &[f64], w: &[f64]) -> f64 {
    assert_eq!(v.len(), w.len());
    (v.iter().zip(w).map(|(v, w)| (v * w).powi(2)).sum::<f64>() / v.len() as f64).sqrt()
}

/// DMNORM. Weighted maximum vector norm. Both slices must have equal length.
pub fn dmnorm(v: &[f64], w: &[f64]) -> f64 {
    assert_eq!(v.len(), w.len());
    v.iter().zip(w).map(|(v, w)| v.abs() * w).fold(0., f64::max)
}

pub(super) fn matrix_norm(
    weights: &[f64],
    lower: usize,
    upper: usize,
    entry: impl Fn(usize, usize) -> f64,
) -> f64 {
    let mut largest = 0_f64;
    for (row, &weight) in weights.iter().enumerate() {
        let first = row.saturating_sub(lower);
        let last = (row + upper).min(weights.len() - 1);
        let mut sum = 0.;
        for (offset, &w) in weights[first..=last].iter().enumerate() {
            sum += entry(row, first + offset).abs() / w;
        }
        largest = largest.max(sum * weight);
    }
    largest
}

/// DFNORM. Induced weighted maximum norm for a native column-major square matrix.
pub fn dfnorm(a: &[f64], weights: &[f64]) -> Result<f64, MatrixError> {
    let n = weights.len();
    check_matrix(a.len(), n, n, n)?;
    Ok(matrix_norm(weights, n - 1, n - 1, |row, col| {
        a[col * n + row]
    }))
}

/// DBNORM. The diagonal occupies row `upper` (zero-based) in each packed column.
/// Extra leading-dimension padding and corner entries are ignored.
pub fn dbnorm(
    a: &[f64],
    leading: usize,
    lower: usize,
    upper: usize,
    weights: &[f64],
) -> Result<f64, MatrixError> {
    let n = weights.len();
    if lower >= n || upper >= n {
        return Err(MatrixError::InvalidDimensions);
    }
    let rows = lower
        .checked_add(upper)
        .and_then(|sum| sum.checked_add(1))
        .ok_or(MatrixError::InvalidDimensions)?;
    check_matrix(a.len(), n, leading, rows)?;
    Ok(matrix_norm(weights, lower, upper, |row, col| {
        a[col * leading + (row + upper - col)]
    }))
}
