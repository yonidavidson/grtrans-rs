//! Single-precision Newton interpolation from the pinned SLATEC POLINT/POLYVL.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PolynomialError {
    LengthMismatch,
    EmptyPolynomial,
    RepeatedAbscissa { first: usize, second: usize },
}

/// Build Newton coefficients in the supplied order. A repeated abscissa stops
/// the calculation at the same point as POLINT and reports both zero-based indices.
pub fn polint(x: &[f32], y: &[f32], coefficients: &mut [f32]) -> Result<(), PolynomialError> {
    if x.len() != y.len() || coefficients.len() < x.len() {
        return Err(PolynomialError::LengthMismatch);
    }
    for k in 0..x.len() {
        coefficients[k] = y[k];
        for i in 0..k {
            let difference = x[i] - x[k];
            if difference == 0. {
                return Err(PolynomialError::RepeatedAbscissa {
                    first: i,
                    second: k,
                });
            }
            coefficients[k] = (coefficients[i] - coefficients[k]) / difference;
        }
    }
    Ok(())
}

/// Evaluate POLINT's polynomial at a point. The output slice receives the first
/// through the requested derivative, including zeros above the polynomial degree.
pub fn polyvl(
    x: &[f32],
    coefficients: &[f32],
    point: f32,
    derivatives: &mut [f32],
) -> Result<f32, PolynomialError> {
    let n = x.len();
    if n == 0 {
        return Err(PolynomialError::EmptyPolynomial);
    }
    if coefficients.len() < n {
        return Err(PolynomialError::LengthMismatch);
    }
    let count = derivatives.len().min(n - 1);
    let mut value = coefficients[0];
    let mut product = 1.;
    if count == 0 {
        for k in 1..n {
            product *= point - x[k - 1];
            value += product * coefficients[k];
        }
        derivatives.fill(0.);
        return Ok(value);
    }

    // These are the two halves of the original WORK array.
    let differences: Vec<_> = x[..n - 1].iter().map(|xi| point - xi).collect();
    let mut weights = Vec::with_capacity(n);
    weights.push(product);
    for (k, &difference) in differences.iter().enumerate() {
        product *= difference;
        weights.push(product);
        value += product * coefficients[k + 1];
    }
    derivatives[..count].copy_from_slice(&coefficients[1..=count]);
    for order in 1..=count {
        for i in 1..n - order {
            weights[i] = differences[order + i - 1] * weights[i - 1] + weights[i];
            derivatives[order - 1] += weights[i] * coefficients[order + i];
        }
    }
    let mut factorial = 1.;
    for (i, derivative) in derivatives[..count].iter_mut().enumerate().skip(1) {
        factorial *= (i + 1) as f32;
        *derivative *= factorial;
    }
    derivatives[count..].fill(0.);
    Ok(value)
}
