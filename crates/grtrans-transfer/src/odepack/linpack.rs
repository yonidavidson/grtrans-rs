//! Dense and banded LU in the storage conventions of ODEPACK's LINPACK.
//! The standalone routines use Fortran column-major buffers and one-based pivots.

/// A factorization keeps its factors and pivot choices even when a diagonal is zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FactorInfo {
    /// One-based row selected at each elimination step.
    pub pivots: Vec<usize>,
    /// Last one-based zero pivot, or zero for a nonsingular factorization.
    pub info: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MatrixError {
    InvalidDimensions,
    InsufficientStorage,
    InvalidPivots,
    Singular(usize),
}

impl std::fmt::Display for MatrixError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidDimensions => {
                f.write_str("invalid LINPACK dimensions or leading dimension")
            }
            Self::InsufficientStorage => {
                f.write_str("matrix or right-hand-side buffer is too short")
            }
            Self::InvalidPivots => f.write_str("invalid LINPACK pivot vector"),
            Self::Singular(i) => write!(f, "zero LINPACK diagonal at column {i}"),
        }
    }
}
impl std::error::Error for MatrixError {}

// Dense row and column storage and LINPACK ABD all admit positive strides.
// With ABD, (row,col) lives at (ml+mu+row-col) + lda*col.
#[derive(Clone, Copy)]
pub(super) struct Layout {
    n: usize,
    lower: usize,
    upper: usize,
    row_stride: usize,
    col_stride: usize,
    offset: usize,
}
impl Layout {
    pub(super) fn rows(n: usize) -> Self {
        Self {
            n,
            lower: n - 1,
            upper: n - 1,
            row_stride: n,
            col_stride: 1,
            offset: 0,
        }
    }
    pub(super) fn columns(n: usize, lda: usize) -> Self {
        Self {
            row_stride: 1,
            col_stride: lda,
            ..Self::rows(n)
        }
    }
    pub(super) fn hessenberg(n: usize, lda: usize) -> Self {
        Self {
            lower: 1,
            ..Self::columns(n, lda)
        }
    }
    pub(super) fn band(n: usize, lda: usize, lower: usize, upper: usize) -> Self {
        Self {
            n,
            lower,
            upper,
            row_stride: 1,
            col_stride: lda - 1,
            offset: lower + upper,
        }
    }
    fn index(self, row: usize, col: usize) -> usize {
        self.offset + row * self.row_stride + col * self.col_stride
    }

    // DGBFA clears the fill-in triangle above the supplied upper band.
    // Entries outside the factorization, including column padding, stay intact.
    fn clear_fill(self, a: &mut [f64], lda: usize) {
        let initial_end = self.n.min(self.offset + 1) - 1;
        for col in self.upper + 1..initial_end {
            let base = col * lda;
            a[base + self.offset - col..base + self.lower].fill(0.);
        }
        for col in initial_end..self.n.min(initial_end + self.n - 1) {
            let base = col * lda;
            a[base..base + self.lower].fill(0.);
        }
    }
    pub(super) fn factor(self, a: &mut [f64]) -> FactorInfo {
        let n = self.n;
        let mut pivots: Vec<_> = (1..=n).collect();
        let mut info = 0;
        let mut last_col = 0;
        for (k, pivot) in pivots.iter_mut().enumerate().take(n - 1) {
            let end = (k + self.lower).min(n - 1);
            let mut p = k;
            for i in k + 1..=end {
                if a[self.index(i, k)].abs() > a[self.index(p, k)].abs() {
                    p = i;
                }
            }
            *pivot = p + 1;
            let diagonal = a[self.index(p, k)];
            if diagonal == 0. {
                info = k + 1;
                continue;
            }
            a.swap(self.index(p, k), self.index(k, k));
            let scale = -1. / diagonal;
            for i in k + 1..=end {
                a[self.index(i, k)] *= scale;
            }
            last_col = last_col.max((p + self.upper).min(n - 1));
            for j in k + 1..=last_col {
                let t = a[self.index(p, j)];
                a.swap(self.index(p, j), self.index(k, j));
                if t != 0. {
                    for i in k + 1..=end {
                        a[self.index(i, j)] += t * a[self.index(i, k)];
                    }
                }
            }
        }
        if a[self.index(n - 1, n - 1)] == 0. {
            info = n;
        }
        FactorInfo { pivots, info }
    }
    pub(super) fn solve(self, a: &[f64], pivots: &[usize], b: &mut [f64], transpose: bool) {
        let n = self.n;
        let width = self.lower + self.upper;
        if transpose {
            // First Uᵀ, then Lᵀ and the row permutations in reverse order.
            for k in 0..n {
                let t =
                    (k.saturating_sub(width)..k).fold(0., |s, i| s + a[self.index(i, k)] * b[i]);
                b[k] = (b[k] - t) / a[self.index(k, k)];
            }
            for k in (0..n - 1).rev() {
                let t = (k + 1..=(k + self.lower).min(n - 1))
                    .fold(0., |s, i| s + a[self.index(i, k)] * b[i]);
                b[k] += t;
                b.swap(k, pivots[k] - 1);
            }
        } else {
            for (k, &pivot) in pivots.iter().take(n - 1).enumerate() {
                b.swap(k, pivot - 1);
                let t = b[k];
                if t != 0. {
                    for (i, bi) in b
                        .iter_mut()
                        .enumerate()
                        .take((k + self.lower).min(n - 1) + 1)
                        .skip(k + 1)
                    {
                        *bi += t * a[self.index(i, k)];
                    }
                }
            }
            for k in (0..n).rev() {
                b[k] /= a[self.index(k, k)];
                let t = -b[k];
                if t != 0. {
                    for (i, bi) in b
                        .iter_mut()
                        .enumerate()
                        .take(k)
                        .skip(k.saturating_sub(width))
                    {
                        *bi += t * a[self.index(i, k)];
                    }
                }
            }
        }
    }

    pub(super) fn checked_solve(
        self,
        a: &[f64],
        pivots: &[usize],
        b: &mut [f64],
        transpose: bool,
    ) -> Result<(), MatrixError> {
        if b.len() < self.n {
            return Err(MatrixError::InsufficientStorage);
        }
        let piv = pivots.get(..self.n).ok_or(MatrixError::InvalidPivots)?;
        for (i, &p) in piv.iter().enumerate() {
            if !(i + 1..=(i + self.lower + 1).min(self.n)).contains(&p) {
                return Err(MatrixError::InvalidPivots);
            }
            if a[self.index(i, i)] == 0. {
                return Err(MatrixError::Singular(i + 1));
            }
        }
        self.solve(a, piv, &mut b[..self.n], transpose);
        Ok(())
    }
}
pub(super) fn check_matrix(
    len: usize,
    n: usize,
    lda: usize,
    rows: usize,
) -> Result<(), MatrixError> {
    if n == 0 || lda < rows {
        return Err(MatrixError::InvalidDimensions);
    }
    let end = (n - 1)
        .checked_mul(lda)
        .and_then(|base| base.checked_add(rows));
    if end.is_none_or(|end| end > len) {
        return Err(MatrixError::InsufficientStorage);
    }
    Ok(())
}
fn band_layout(
    len: usize,
    n: usize,
    lda: usize,
    ml: usize,
    mu: usize,
) -> Result<Layout, MatrixError> {
    if ml >= n || mu >= n {
        return Err(MatrixError::InvalidDimensions);
    }
    let rows = ml
        .checked_mul(2)
        .and_then(|d| d.checked_add(mu))
        .and_then(|d| d.checked_add(1))
        .ok_or(MatrixError::InvalidDimensions)?;
    check_matrix(len, n, lda, rows)?;
    Ok(Layout::band(n, lda, ml, mu))
}

/// Factor a dense column-major matrix in place. `lda` is its column stride.
pub fn dgefa(a: &mut [f64], lda: usize, n: usize) -> Result<FactorInfo, MatrixError> {
    check_matrix(a.len(), n, lda, n)?;
    Ok(Layout::columns(n, lda).factor(a))
}
/// Solve with DGEFA factors in place. Set `transpose` for the native nonzero JOB.
pub fn dgesl(
    a: &[f64],
    lda: usize,
    n: usize,
    pivots: &[usize],
    b: &mut [f64],
    transpose: bool,
) -> Result<(), MatrixError> {
    check_matrix(a.len(), n, lda, n)?;
    Layout::columns(n, lda).checked_solve(a, pivots, b, transpose)
}
/// Factor a LINPACK band matrix. The zero-based diagonal storage row is `ml+mu`.
/// Each column needs at least `2*ml+mu+1` slots to hold pivot-generated fill.
pub fn dgbfa(
    a: &mut [f64],
    lda: usize,
    n: usize,
    ml: usize,
    mu: usize,
) -> Result<FactorInfo, MatrixError> {
    let layout = band_layout(a.len(), n, lda, ml, mu)?;
    layout.clear_fill(a, lda);
    Ok(layout.factor(a))
}
/// Solve with DGBFA factors in place, optionally for the transposed matrix.
pub fn dgbsl(
    a: &[f64],
    lda: usize,
    n: usize,
    ml: usize,
    mu: usize,
    pivots: &[usize],
    b: &mut [f64],
    transpose: bool,
) -> Result<(), MatrixError> {
    band_layout(a.len(), n, lda, ml, mu)?.checked_solve(a, pivots, b, transpose)
}
