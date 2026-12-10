//! Block-tridiagonal factorization DDECBT and substitution DSOLBT.
use super::Chord;

pub(super) struct Blocks {
    size: usize,
    diagonal: Vec<Vec<f64>>,
    upper: Vec<Vec<f64>>,
    lower: Vec<Vec<f64>>,
}

impl Blocks {
    pub(super) fn new(n: usize, size: usize) -> Self {
        let zero = vec![vec![0.; size * size]; n / size];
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
        let n = self.diagonal.len();
        assert!(i < n && j < n, "block matrix index out of range");
        let block = if i == j {
            &mut self.diagonal[i]
        } else if j == i + 1 || (i == n - 1 && j == n - 3) {
            &mut self.upper[i]
        } else if i == j + 1 || (i == 0 && j == 2) {
            &mut self.lower[i]
        } else {
            panic!("entry outside DLSOIBT block pattern")
        };
        block[(row % m) * m + col % m] += value;
    }
    pub(super) fn scale(&mut self, factor: f64) {
        for x in self
            .diagonal
            .iter_mut()
            .chain(&mut self.upper)
            .chain(&mut self.lower)
            .flatten()
        {
            *x *= factor;
        }
    }
    pub(super) fn factor(mut self) -> Result<BlockLu, usize> {
        let m = self.size;
        let last = self.diagonal.len() - 1;
        let mut diagonal = Vec::with_capacity(last + 1);
        let first =
            Chord::factor_rows(m, std::mem::take(&mut self.diagonal[0])).map_err(|_| 1usize)?;
        solve_columns(&first, &mut self.upper[0], m);
        solve_columns(&first, &mut self.lower[0], m);
        diagonal.push(first);
        subtract_product(&mut self.upper[1], &self.lower[1], &self.lower[0], m);
        for k in 1..last {
            subtract_product(&mut self.diagonal[k], &self.lower[k], &self.upper[k - 1], m);
            let d =
                Chord::factor_rows(m, std::mem::take(&mut self.diagonal[k])).map_err(|_| k + 1)?;
            solve_columns(&d, &mut self.upper[k], m);
            diagonal.push(d);
        }
        subtract_product(
            &mut self.lower[last],
            &self.upper[last],
            &self.upper[last - 2],
            m,
        );
        subtract_product(
            &mut self.diagonal[last],
            &self.lower[last],
            &self.upper[last - 1],
            m,
        );
        diagonal.push(
            Chord::factor_rows(m, std::mem::take(&mut self.diagonal[last]))
                .map_err(|_| last + 1)?,
        );
        Ok(BlockLu {
            size: m,
            diagonal,
            upper: self.upper,
            lower: self.lower,
        })
    }
}

fn subtract_product(out: &mut [f64], a: &[f64], b: &[f64], m: usize) {
    for i in 0..m {
        for j in 0..m {
            let dot = (0..m).map(|k| a[i * m + k] * b[k * m + j]).sum::<f64>();
            out[i * m + j] -= dot;
        }
    }
}
fn solve_columns(lu: &Chord, block: &mut [f64], m: usize) {
    let mut column = vec![0.; m];
    for j in 0..m {
        for i in 0..m {
            column[i] = block[i * m + j];
        }
        lu.solve(&mut column);
        for i in 0..m {
            block[i * m + j] = column[i];
        }
    }
}
#[derive(Clone)]
pub(super) struct BlockLu {
    size: usize,
    diagonal: Vec<Chord>,
    upper: Vec<Vec<f64>>,
    lower: Vec<Vec<f64>>,
}
impl BlockLu {
    pub(super) fn solve(&self, y: &mut [f64]) {
        let m = self.size;
        let last = self.diagonal.len() - 1;
        self.diagonal[0].solve(&mut y[..m]);
        for k in 1..=last {
            let (past, next) = y.split_at_mut(k * m);
            let block = &mut next[..m];
            for (i, v) in block.iter_mut().enumerate() {
                let dot = |a: &[f64], rhs: &[f64]| {
                    a[i * m..(i + 1) * m]
                        .iter()
                        .zip(rhs)
                        .map(|(x, y)| x * y)
                        .sum::<f64>()
                };
                let mut sum = dot(&self.lower[k], &past[(k - 1) * m..]);
                if k == last {
                    sum += dot(&self.upper[k], &past[(k - 2) * m..]);
                }
                *v -= sum;
            }
            self.diagonal[k].solve(block);
        }
        for k in (0..last).rev() {
            let (lhs, rhs) = y.split_at_mut((k + 1) * m);
            for (v, row) in lhs[k * m..].iter_mut().zip(self.upper[k].chunks_exact(m)) {
                *v -= row.iter().zip(rhs.iter()).map(|(a, b)| a * b).sum::<f64>();
            }
        }
        let (first, tail) = y.split_at_mut(m);
        for (v, row) in first.iter_mut().zip(self.lower[0].chunks_exact(m)) {
            *v -= row.iter().zip(&tail[m..]).map(|(a, b)| a * b).sum::<f64>();
        }
    }
}
