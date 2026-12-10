//! ODEPACK's square upper Hessenberg LU and rectangular Hessenberg QR routines.
//! Matrix slices use Fortran column-major order and LU pivots are one-based.
use super::blas::{dot, euclidean};
use super::linpack::{check_matrix, Layout, MatrixError};

pub(super) fn rotate(values: &mut [f64], i: usize, (c, s): (f64, f64)) {
    let (x, y) = (values[i], values[i + 1]);
    values[i] = c * x - s * y;
    values[i + 1] = s * x + c * y;
}

/// Transform one appended column and generate its next Givens rotation.
pub(super) fn qr_column(column: &mut [f64], rotations: &[(f64, f64)]) -> (f64, f64) {
    for (i, &rotation) in rotations.iter().enumerate() {
        rotate(column, i, rotation);
    }
    let k = rotations.len();
    let (x, y) = (column[k], column[k + 1]);
    let (c, s) = if y == 0. {
        (1., 0.)
    } else if y.abs() >= x.abs() {
        let t = x / y;
        let s = -1. / (1. + t * t).sqrt();
        (-s * t, s)
    } else {
        let t = y / x;
        let c = 1. / (1. + t * t).sqrt();
        (c, -c * t)
    };
    // Native DHEQR leaves the old subdiagonal in storage.
    column[k] = c * x - s * y;
    (c, s)
}

pub(super) fn eliminate(column: &mut [f64], row: usize, pivot: usize, multiplier: f64) {
    column.swap(row, pivot);
    column[row + 1] += column[row] * multiplier;
}

/// Pivot the preceding column and eliminate its subdiagonal from the new column.
pub(super) fn finish_lu_column(previous: &mut [f64], column: &mut [f64], row: usize) -> usize {
    let pivot = if previous[row + 1].abs() > previous[row].abs() {
        row + 1
    } else {
        row
    };
    if previous[pivot] != 0. {
        previous.swap(pivot, row);
        previous[row + 1] *= -1. / previous[row];
        eliminate(column, row, pivot, previous[row + 1]);
    }
    pivot
}

/// DHEFA. With `append`, extend factors of order n−1 using the newly supplied
/// row and column. Returns the native one-based zero pivot status.
pub fn dhefa(
    a: &mut [f64],
    lda: usize,
    n: usize,
    pivots: &mut [usize],
    append: bool,
) -> Result<usize, MatrixError> {
    check_matrix(a.len(), n, lda, n)?;
    let pivots = pivots
        .get_mut(..n)
        .ok_or(MatrixError::InsufficientStorage)?;
    if !append {
        let factor = Layout::hessenberg(n, lda).factor(a);
        pivots.copy_from_slice(&factor.pivots);
        return Ok(factor.info);
    }
    if n < 2 {
        return Err(MatrixError::InvalidDimensions);
    }
    let row = n - 2;
    for (i, &p) in pivots[..row].iter().enumerate() {
        if p != i + 1 && p != i + 2 {
            return Err(MatrixError::InvalidPivots);
        }
    }
    let (old, column) = a.split_at_mut((n - 1) * lda);
    for (i, &p) in pivots[..row].iter().enumerate() {
        eliminate(column, i, p - 1, old[i * lda + i + 1]);
    }
    let previous = &mut old[row * lda..];
    pivots[row] = finish_lu_column(previous, column, row) + 1;
    pivots[n - 1] = n;
    Ok(if column[n - 1] == 0. {
        n
    } else if previous[row] == 0. {
        n - 1
    } else {
        0
    })
}

/// DHESL. Solve a square system in place using DHEFA factors.
pub fn dhesl(
    a: &[f64],
    lda: usize,
    n: usize,
    pivots: &[usize],
    b: &mut [f64],
) -> Result<(), MatrixError> {
    check_matrix(a.len(), n, lda, n)?;
    Layout::hessenberg(n, lda).checked_solve(a, pivots, b, false)
}

/// DHEQR. Factor an (n+1)×n matrix or update its last column, retaining
/// the previously computed rotations and all leading-dimension padding.
pub fn dheqr(
    a: &mut [f64],
    lda: usize,
    n: usize,
    rotations: &mut [(f64, f64)],
    append: bool,
) -> Result<usize, MatrixError> {
    let rows = n.checked_add(1).ok_or(MatrixError::InvalidDimensions)?;
    check_matrix(a.len(), n, lda, rows)?;
    let rotations = rotations
        .get_mut(..n)
        .ok_or(MatrixError::InsufficientStorage)?;
    let first = if append { n - 1 } else { 0 };
    let mut info = 0;
    for k in first..n {
        let column = &mut a[k * lda..k * lda + rows];
        rotations[k] = qr_column(column, &rotations[..k]);
        if column[k] == 0. {
            info = k + 1;
        }
    }
    Ok(info)
}

/// DHELS. Solve the least-squares problem using DHEQR factors. The final
/// transformed right-hand-side value is retained after the n solution entries.
pub fn dhels(
    a: &[f64],
    lda: usize,
    n: usize,
    rotations: &[(f64, f64)],
    b: &mut [f64],
) -> Result<(), MatrixError> {
    let rows = n.checked_add(1).ok_or(MatrixError::InvalidDimensions)?;
    check_matrix(a.len(), n, lda, rows)?;
    if rotations.len() < n || b.len() < rows {
        return Err(MatrixError::InsufficientStorage);
    }
    for k in 0..n {
        if a[k * lda + k] == 0. {
            return Err(MatrixError::Singular(k + 1));
        }
    }
    for (i, &rotation) in rotations[..n].iter().enumerate() {
        rotate(b, i, rotation);
    }
    for k in (0..n).rev() {
        b[k] /= a[k * lda + k];
        let t = -b[k];
        for (value, &coefficient) in b[..k].iter_mut().zip(&a[k * lda..]) {
            *value += t * coefficient;
        }
    }
    Ok(())
}

/// DORTHOG. Orthogonalize a new vector against the last `window` basis vectors.
/// Only the corresponding entries in the active Hessenberg column are updated.
pub fn dorthog<const N: usize>(
    v: &mut [f64; N],
    basis: &[[f64; N]],
    col: &mut [f64],
    window: usize,
) -> Result<f64, MatrixError> {
    if col.len() < basis.len() {
        return Err(MatrixError::InsufficientStorage);
    }
    let initial = euclidean(v);
    let start = basis.len().saturating_sub(window);
    for i in start..basis.len() {
        col[i] = dot(&basis[i], v);
        super::blas::daxpy(N, -col[i], &basis[i], 1, v, 1)
            .expect("unit-stride arrays have N entries");
    }
    let length = euclidean(v);
    if initial + 0.001 * length != initial {
        return Ok(length);
    }
    let mut removed = 0.;
    for i in start..basis.len() {
        let factor = -dot(&basis[i], v);
        if col[i] + 0.001 * factor == col[i] {
            continue;
        }
        col[i] -= factor;
        super::blas::daxpy(N, factor, &basis[i], 1, v, 1)
            .expect("unit-stride arrays have N entries");
        removed += factor * factor;
    }
    if removed == 0. {
        Ok(length)
    } else {
        Ok((length * length - removed).max(0.).sqrt())
    }
}
