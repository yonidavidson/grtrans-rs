//! Double-precision level-1 BLAS shipped in ODEPACK's `opkda2.f`.
//!
//! Each vector is a backing slice, a logical length and a signed increment.
//! Negative increments start at the last selected slot. A zero increment
//! repeatedly selects the first slot. For a nonempty norm, DNRM2 requires
//! a positive increment. Empty operations need no storage.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VectorError {
    /// The backing slice does not contain all selected elements.
    InsufficientStorage,
    /// DNRM2 requires a positive increment for a nonempty vector.
    NonPositiveNormIncrement,
}

impl std::fmt::Display for VectorError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InsufficientStorage => f.write_str("strided vector exceeds its backing slice"),
            Self::NonPositiveNormIncrement => f.write_str("DNRM2 requires a positive increment"),
        }
    }
}
impl std::error::Error for VectorError {}

fn indices(
    n: usize,
    increment: isize,
    len: usize,
) -> Result<impl ExactSizeIterator<Item = usize>, VectorError> {
    let stride = increment.unsigned_abs();
    if n != 0 && (n - 1).checked_mul(stride).is_none_or(|last| last >= len) {
        return Err(VectorError::InsufficientStorage);
    }
    Ok((0..n).map(move |i| {
        if increment < 0 {
            (n - 1 - i) * stride
        } else {
            i * stride
        }
    }))
}

/// Add `a*x` to `y`. A zero multiplier leaves the destination untouched.
pub fn daxpy(
    n: usize,
    a: f64,
    x: &[f64],
    incx: isize,
    y: &mut [f64],
    incy: isize,
) -> Result<(), VectorError> {
    if a == 0. {
        return Ok(());
    }
    let pairs = indices(n, incx, x.len())?.zip(indices(n, incy, y.len())?);
    for (i, j) in pairs {
        y[j] += a * x[i];
    }
    Ok(())
}

/// Copy the selected elements of `x` to `y` in traversal order.
pub fn dcopy(
    n: usize,
    x: &[f64],
    incx: isize,
    y: &mut [f64],
    incy: isize,
) -> Result<(), VectorError> {
    let pairs = indices(n, incx, x.len())?.zip(indices(n, incy, y.len())?);
    for (i, j) in pairs {
        y[j] = x[i];
    }
    Ok(())
}

/// Return the inner product in the native accumulation order.
pub fn ddot(n: usize, x: &[f64], incx: isize, y: &[f64], incy: isize) -> Result<f64, VectorError> {
    let pairs = indices(n, incx, x.len())?.zip(indices(n, incy, y.len())?);
    Ok(pairs.fold(0., |sum, (i, j)| sum + x[i] * y[j]))
}

/// Scale the selected elements in place.
pub fn dscal(n: usize, a: f64, x: &mut [f64], incx: isize) -> Result<(), VectorError> {
    for i in indices(n, incx, x.len())? {
        x[i] *= a;
    }
    Ok(())
}

/// Return the one-based logical index of the first maximum absolute value.
/// An empty vector returns zero, as in IDAMAX.
pub fn idamax(n: usize, x: &[f64], incx: isize) -> Result<usize, VectorError> {
    let mut positions = indices(n, incx, x.len())?.enumerate();
    let Some((_, first)) = positions.next() else {
        return Ok(0);
    };
    let mut best = 1;
    let mut magnitude = x[first].abs();
    for (j, i) in positions {
        if x[i].abs() > magnitude {
            magnitude = x[i].abs();
            best = j + 1;
        }
    }
    Ok(best)
}

/// Euclidean norm with the small- and large-value scaling of the bundled BLAS.
pub fn dnrm2(n: usize, x: &[f64], incx: isize) -> Result<f64, VectorError> {
    if n > 0 && incx <= 0 {
        return Err(VectorError::NonPositiveNormIncrement);
    }
    Ok(norm_values(indices(n, incx, x.len())?.map(|i| x[i])))
}

// DNRM2 uses an unscaled sum in the ordinary range and rescales extreme terms.
pub(super) fn norm_values(x: impl ExactSizeIterator<Item = f64>) -> f64 {
    let n = x.len();
    let mut sum = 0.;
    let mut largest = 0_f64;
    let mut normal = false;
    let mut large = false;
    for v in x {
        if v.is_nan() {
            return f64::NAN;
        }
        let abs = v.abs();
        if !normal && abs > 8.232e-11 {
            sum = (sum * largest) * largest;
            normal = true;
        }
        if normal && !large && abs >= 1.304e19 / n as f64 {
            sum = (sum / v) / v;
            largest = abs;
            large = true;
        }
        if normal && !large {
            sum += v * v;
        } else if abs > largest {
            sum = 1. + sum * (largest / v).powi(2);
            largest = abs;
        } else if largest != 0. {
            sum += (v / largest).powi(2);
        }
    }
    if normal && !large {
        sum.sqrt()
    } else {
        largest * sum.sqrt()
    }
}

pub(super) fn dot<const N: usize>(a: &[f64; N], b: &[f64; N]) -> f64 {
    ddot(N, a, 1, b, 1).expect("unit-stride arrays have N entries")
}
pub(super) fn euclidean<const N: usize>(x: &[f64; N]) -> f64 {
    norm_values(x.iter().copied())
}
