use grtrans_transfer::odepack::{KrylovSystem, PreconditionerError, SolveSide, System};
pub const N: usize = 4;
pub struct Problem(pub f64);
impl System<N> for Problem {
    fn rhs(&self, _: f64, y: &[f64; N]) -> [f64; N] {
        std::array::from_fn(|i| {
            let mut v = -((2 * (i + 1) + 1) as f64) * y[i];
            if i > 0 {
                v += 0.375 * y[i - 1];
            }
            if i + 1 < N {
                v += 0.375 * y[i + 1];
            }
            v * self.0
        })
    }
}
impl KrylovSystem<N> for Problem {
    fn precondition(
        &self,
        _: f64,
        _: &[f64; N],
        _: &[f64; N],
        hl: f64,
        _: SolveSide,
        b: &mut [f64; N],
    ) -> Result<(), PreconditionerError> {
        for (i, x) in b.iter_mut().enumerate() {
            *x /= 1. + hl * self.0 * (2 * (i + 1) + 1) as f64;
        }
        Ok(())
    }
}
