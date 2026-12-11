//! ODEPACK block-tridiagonal factorization and substitution. Each of the
//! three arrays stores N consecutive column-major M×M blocks. The last upper
//! block represents (N,N−2) and the first lower block represents (1,3).
use super::linpack::{Layout, MatrixError};

#[derive(Clone)]
pub(super) struct Blocks {
    size: usize,
    diagonal: Vec<f64>,
    upper: Vec<f64>,
    lower: Vec<f64>,
}

impl Blocks {
    pub(super) fn new(n: usize, size: usize) -> Self {
        let zero = vec![0.; n * size];
        Self {
            size,
            diagonal: zero.clone(),
            upper: zero.clone(),
            lower: zero,
        }
    }
    pub(super) fn add(&mut self, row: usize, col: usize, value: f64) {
        let m = self.size;
        let i = row / m;
        let j = col / m;
        let n = self.diagonal.len() / (m * m);
        assert!(i < n && j < n, "block matrix index out of range");
        let block = if i == j {
            &mut self.diagonal
        } else if j == i + 1 || (i == n - 1 && j == n - 3) {
            &mut self.upper
        } else if i == j + 1 || (i == 0 && j == 2) {
            &mut self.lower
        } else {
            panic!("entry outside DLSOIBT block pattern")
        };
        block[i * m * m + col % m * m + row % m] += value;
    }
    pub(super) fn scale(&mut self, factor: f64) {
        for x in self
            .diagonal
            .iter_mut()
            .chain(&mut self.upper)
            .chain(&mut self.lower)
        {
            *x *= factor;
        }
    }
    pub(super) fn factor(mut self) -> Result<BlockLu, usize> {
        let m = self.size;
        let n = self.diagonal.len() / (m * m);
        let mut pivots = vec![0; m * n];
        factor(
            m,
            n,
            &mut self.diagonal,
            &mut self.upper,
            &mut self.lower,
            &mut pivots,
        )?;
        Ok(BlockLu {
            blocks: self,
            pivots,
        })
    }
}

fn lengths(m: usize, n: usize) -> Result<(usize, usize), MatrixError> {
    if m == 0 || n < 4 {
        return Err(MatrixError::InvalidDimensions);
    }
    let equations = m.checked_mul(n).ok_or(MatrixError::InvalidDimensions)?;
    let words = equations
        .checked_mul(m)
        .ok_or(MatrixError::InvalidDimensions)?;
    Ok((equations, words))
}

fn subtract_product(out: &mut [f64], left: &[f64], right: &[f64], m: usize) {
    for (column, dest) in right.chunks_exact(m).zip(out.chunks_exact_mut(m)) {
        for (i, value) in dest.iter_mut().enumerate() {
            *value -= row_dot(left, m, i, column);
        }
    }
}

fn row_dot(block: &[f64], size: usize, row: usize, vector: &[f64]) -> f64 {
    block[row..]
        .iter()
        .step_by(size)
        .zip(vector)
        .map(|(x, y)| x * y)
        .sum()
}

/// DDECBT. Factor in place, filling M×N one-based pivots. A singular diagonal
/// block returns its one-based block number and leaves the partial native factors.
/// A complete factorization returns zero.
pub fn ddecbt(
    m: usize,
    n: usize,
    a: &mut [f64],
    b: &mut [f64],
    c: &mut [f64],
    pivots: &mut [usize],
) -> Result<usize, MatrixError> {
    let (equations, words) = lengths(m, n)?;
    if a.len() < words || b.len() < words || c.len() < words || pivots.len() < equations {
        return Err(MatrixError::InsufficientStorage);
    }
    Ok(factor(m, n, a, b, c, pivots).err().unwrap_or(0))
}

fn factor(
    m: usize,
    n: usize,
    a: &mut [f64],
    b: &mut [f64],
    c: &mut [f64],
    pivots: &mut [usize],
) -> Result<(), usize> {
    let layout = Layout::columns(m, m);
    let width = m * m;
    let block = |k: usize| k * width..(k + 1) * width;
    for k in 0..n {
        if k == 1 {
            subtract_product(&mut b[block(1)], &c[block(1)], &c[block(0)], m);
        }
        if k == n - 1 {
            subtract_product(&mut c[block(k)], &b[block(k)], &b[block(k - 2)], m);
        }
        let d = &mut a[block(k)];
        if k > 0 {
            subtract_product(d, &c[block(k)], &b[block(k - 1)], m);
        }
        let info = layout.factor(d);
        let ip = &mut pivots[k * m..(k + 1) * m];
        ip.copy_from_slice(&info.pivots);
        if info.info != 0 {
            return Err(k + 1);
        }
        if k < n - 1 {
            for column in b[block(k)].chunks_exact_mut(m) {
                layout.solve(d, ip, column, false);
            }
        }
        if k == 0 {
            for column in c[block(k)].chunks_exact_mut(m) {
                layout.solve(d, ip, column, false);
            }
        }
    }
    Ok(())
}

#[derive(Clone)]
pub(super) struct BlockLu {
    blocks: Blocks,
    pivots: Vec<usize>,
}
impl BlockLu {
    pub(super) fn solve(&self, y: &mut [f64]) {
        let a = &self.blocks;
        solve(
            a.size,
            self.pivots.len() / a.size,
            &a.diagonal,
            &a.upper,
            &a.lower,
            &self.pivots,
            y,
        );
    }
}

/// DSOLBT. Solve another right-hand side with the factors produced by DDECBT.
/// Invalid dimensions, pivots or singular factors leave the right-hand side intact.
pub fn dsolbt(
    m: usize,
    n: usize,
    a: &[f64],
    b: &[f64],
    c: &[f64],
    pivots: &[usize],
    y: &mut [f64],
) -> Result<(), MatrixError> {
    let (equations, words) = lengths(m, n)?;
    if a.len() < words
        || b.len() < words
        || c.len() < words
        || pivots.len() < equations
        || y.len() < equations
    {
        return Err(MatrixError::InsufficientStorage);
    }
    for (k, ip) in pivots[..equations].chunks_exact(m).enumerate() {
        for (i, &p) in ip.iter().enumerate() {
            if !(i + 1..=m).contains(&p) {
                return Err(MatrixError::InvalidPivots);
            }
            if a[k * m * m + i * m + i] == 0. {
                return Err(MatrixError::Singular(k * m + i + 1));
            }
        }
    }
    solve(m, n, a, b, c, pivots, &mut y[..equations]);
    Ok(())
}

fn solve(m: usize, n: usize, a: &[f64], b: &[f64], c: &[f64], pivots: &[usize], y: &mut [f64]) {
    let layout = Layout::columns(m, m);
    let block = |k: usize| k * m * m..(k + 1) * m * m;
    for k in 0..n {
        let (past, next) = y.split_at_mut(k * m);
        let current = &mut next[..m];
        if k > 0 {
            for (i, value) in current.iter_mut().enumerate() {
                let mut dot = row_dot(&c[block(k)], m, i, &past[(k - 1) * m..]);
                if k == n - 1 {
                    dot += row_dot(&b[block(k)], m, i, &past[(k - 2) * m..]);
                }
                *value -= dot;
            }
        }
        layout.solve(&a[block(k)], &pivots[k * m..(k + 1) * m], current, false);
    }
    for k in (0..n - 1).rev() {
        let (past, next) = y.split_at_mut((k + 1) * m);
        for (i, value) in past[k * m..].iter_mut().enumerate() {
            *value -= row_dot(&b[block(k)], m, i, next);
        }
    }
    let (first, rest) = y.split_at_mut(m);
    for (i, value) in first.iter_mut().enumerate() {
        *value -= row_dot(&c[block(0)], m, i, &rest[m..]);
    }
}

/// DSLSBT. Solve with the original ODEPACK real and integer work arrays.
/// IWM starts with MB and NB. The factors begin at WM(3), pivots at IWM(21).
pub fn dslsbt(wm: &[f64], iwm: &[i32], x: &mut [f64]) -> Result<(), MatrixError> {
    let &[m, n, ..] = iwm else {
        return Err(MatrixError::InsufficientStorage);
    };
    let (m, n) = (
        usize::try_from(m).map_err(|_| MatrixError::InvalidDimensions)?,
        usize::try_from(n).map_err(|_| MatrixError::InvalidDimensions)?,
    );
    let (equations, words) = lengths(m, n)?;
    let real = wm
        .get(2..)
        .and_then(|buf| buf.get(..words.checked_mul(3)?))
        .ok_or(MatrixError::InsufficientStorage)?;
    let raw = iwm
        .get(20..)
        .and_then(|buf| buf.get(..equations))
        .ok_or(MatrixError::InsufficientStorage)?;
    let pivots = raw
        .iter()
        .map(|&p| usize::try_from(p).map_err(|_| MatrixError::InvalidPivots))
        .collect::<Result<Vec<_>, _>>()?;
    let (a, rest) = real.split_at(words);
    let (b, c) = rest.split_at(words);
    dsolbt(m, n, a, b, c, &pivots, x)
}
