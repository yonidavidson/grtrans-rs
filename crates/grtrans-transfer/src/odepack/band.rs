//! ODEPACK band storage and LINPACK's DGBFA/DGBSL (zero-based indices).
use super::{linpack::Layout, norm, Strategy, System};

#[derive(Clone)]
pub struct BandMatrix {
    n: usize,
    lower: usize,
    upper: usize,
    leading: usize,
    pub(super) data: Vec<f64>,
}
impl BandMatrix {
    pub(super) fn new(n: usize, lower: usize, upper: usize) -> Self {
        let leading = 2 * lower + upper + 1;
        Self {
            n,
            lower,
            upper,
            leading,
            data: vec![0.; leading * n],
        }
    }
    /// Set a Jacobian entry in the declared band, using matrix row and column.
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(
            row < self.n && col < self.n && row <= col + self.lower && col <= row + self.upper,
            "Jacobian entry outside declared band"
        );
        let pos = self.index(row, col);
        self.data[pos] = value;
    }
    pub(super) fn add(&mut self, row: usize, col: usize, value: f64) {
        assert!(
            row < self.n && col < self.n && self.row_range(col).contains(&row),
            "matrix entry outside declared band"
        );
        let pos = self.index(row, col);
        self.data[pos] += value;
    }
    fn index(&self, row: usize, col: usize) -> usize {
        col * self.leading + (self.lower + self.upper + row - col)
    }
    fn row_range(&self, col: usize) -> std::ops::RangeInclusive<usize> {
        col.saturating_sub(self.upper)..=(col + self.lower).min(self.n - 1)
    }

    pub(super) fn prepare<const N: usize>(
        system: &impl System<N>,
        time: f64,
        y: &[f64; N],
        rhs: &[f64; N],
        weights: &[f64; N],
        h: f64,
        hl: f64,
        widths: (usize, usize),
        strategy: Strategy,
    ) -> (Option<BandLu>, f64, usize) {
        let (lower, upper) = widths;
        let mut jac = Self::new(N, lower, upper);
        let mut calls = 0;
        if system.banded_jacobian(time, y, &mut jac) {
            for v in &mut jac.data {
                *v *= -hl;
            }
        } else {
            // DPRJA, MITER=5. Disjoint columns share one RHS evaluation.
            let mut r0 = 1000. * h.abs() * f64::EPSILON * (N as f64) * strategy.norm(rhs, weights);
            if r0 == 0. {
                r0 = 1.;
            }
            let delta = std::array::from_fn::<_, N, _>(|j| {
                (f64::EPSILON.sqrt() * y[j].abs()).max(r0 / weights[j])
            });
            let width = lower + upper + 1;
            calls = width.min(N);
            for first in 0..calls {
                let mut perturbed = *y;
                for j in (first..N).step_by(width) {
                    perturbed[j] += delta[j];
                }
                let shifted = system.rhs(time, &perturbed);
                for j in (first..N).step_by(width) {
                    for i in jac.row_range(j) {
                        jac.set(i, j, (shifted[i] - rhs[i]) * (-hl / delta[j]));
                    }
                }
            }
        }
        // DBNORM sums in column order before the identity is added.
        let mut sums = [0.; N];
        for col in 0..N {
            for row in jac.row_range(col) {
                sums[row] += jac.data[jac.index(row, col)].abs() / weights[col];
            }
            let diag = jac.index(col, col);
            jac.data[diag] += 1.;
        }
        let pdnorm = norm(&sums, weights) / hl.abs();
        (jac.factor(), pdnorm, calls)
    }

    pub(super) fn factor(self) -> Option<BandLu> {
        self.factor_with_info().ok()
    }

    pub(super) fn factor_with_info(mut self) -> Result<BandLu, usize> {
        // BandMatrix starts with zeroed fill rows.
        let result = self.layout().factor(&mut self.data);
        if result.info != 0 {
            return Err(result.info);
        }
        Ok(BandLu {
            matrix: self,
            pivot: result.pivots,
        })
    }
    fn layout(&self) -> Layout {
        Layout::band(self.n, self.leading, self.lower, self.upper)
    }
}

#[derive(Clone)]
pub(super) struct BandLu {
    matrix: BandMatrix,
    pivot: Vec<usize>,
}
impl BandLu {
    pub(super) fn solve(&self, b: &mut [f64]) {
        self.matrix
            .layout()
            .solve(&self.matrix.data, &self.pivot, b, false);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pivoting_creates_fill_outside_the_original_band() {
        // The first diagonal vanishes and the first column must pivot on row two.
        let rows = [
            [0., 3., 0., 0.],
            [2., 4., 1., 0.],
            [0., 5., 2., 6.],
            [0., 0., 7., 1.],
        ];
        let x = [1., -2., 3., 4.];
        let mut b = rows.map(|row| row.into_iter().zip(x).map(|(a, b)| a * b).sum());
        let mut matrix = BandMatrix::new(4, 1, 1);
        for j in 0..4 {
            for i in matrix.row_range(j) {
                matrix.set(i, j, rows[i][j]);
            }
        }
        matrix.factor().unwrap().solve(&mut b);
        for (got, want) in b.into_iter().zip(x) {
            assert!((got - want).abs() < 1e-12);
        }
    }
}
