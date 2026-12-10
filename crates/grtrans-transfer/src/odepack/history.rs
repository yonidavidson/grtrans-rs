//! Dense output from the Nordsieck history stored by ODEPACK.

/// The current mesh point and scaling of the saved polynomial.
/// `step` scales its coefficients. `last_step` sets its interpolation interval.
#[derive(Clone, Copy, Debug)]
pub struct HistoryStep {
    pub time: f64,
    pub step: f64,
    pub last_step: f64,
    pub order: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HistoryError {
    /// DINTDY IFLAG = -1.
    DerivativeOrder,
    /// DINTDY IFLAG = -2.
    TimeOutsideStep,
    /// The supplied history storage or step parameters are inconsistent.
    InvalidHistory,
}

impl HistoryStep {
    /// Evaluate DINTDY from Fortran-layout YH columns. Column j holds
    /// h^j/j! times the jth derivative at the current mesh point.
    /// The output length selects the active equations and may be smaller
    /// than the column stride after an equation-count reduction.
    pub fn derivative(
        &self,
        time: f64,
        derivative: i32,
        columns: &[f64],
        stride: usize,
        output: &mut [f64],
    ) -> Result<(), HistoryError> {
        if derivative < 0 || derivative as usize > self.order {
            return Err(HistoryError::DerivativeOrder);
        }
        if self.order > 12
            || self.step == 0.0
            || !self.step.is_finite()
            || !self.last_step.is_finite()
            || !self.time.is_finite()
            || stride < output.len()
            || self
                .order
                .checked_mul(stride)
                .and_then(|n| n.checked_add(output.len()))
                .is_none_or(|n| n > columns.len())
        {
            return Err(HistoryError::InvalidHistory);
        }
        let slack =
            100. * f64::EPSILON * (self.time.abs() + self.last_step.abs()).copysign(self.last_step);
        let first = self.time - self.last_step - slack;
        if !time.is_finite() || (time - first) * (time - self.time) > 0. {
            return Err(HistoryError::TimeOutsideStep);
        }
        let k = derivative as usize;
        let point = (time - self.time) / self.step;
        let factor = |j: usize| ((j + 1 - k)..=j).product::<usize>() as f64;
        let coefficient = factor(self.order);
        for (value, &y) in output.iter_mut().zip(&columns[self.order * stride..]) {
            *value = coefficient * y;
        }
        for j in (k..self.order).rev() {
            let coefficient = factor(j);
            for (value, &y) in output.iter_mut().zip(&columns[j * stride..]) {
                *value = coefficient * y + point * *value;
            }
        }
        if k > 0 {
            let scale = self.step.powi(-derivative);
            for value in output {
                *value *= scale;
            }
        }
        Ok(())
    }
}
