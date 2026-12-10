//! Single-interval DELO operators from radtrans_integrate.f90.
use crate::{imatrix_4, matmul, matvec};
pub type Matrix = [[f64; 4]; 4];
pub type Stokes = [f64; 4];

pub fn invert_thick(f: f64, g: f64, kp: &Matrix, identity: &Matrix) -> (Matrix, Matrix) {
    let m = std::array::from_fn(|i| std::array::from_fn(|j| identity[i][j] + (f - g) * kp[i][j]));
    (m, imatrix_4(&m))
}
pub fn source_thick(inverse: &Matrix, f: f64, g: f64, s: &Stokes, s1: &Stokes) -> Stokes {
    matvec(
        inverse,
        &std::array::from_fn(|i| (f - g) * s[i] + g * s1[i]),
    )
}
pub fn propagation_thick(
    inverse: &Matrix,
    e: f64,
    g: f64,
    k1: &Matrix,
    identity: &Matrix,
) -> Matrix {
    let m = std::array::from_fn(|i| std::array::from_fn(|j| e * identity[i][j] - g * k1[i][j]));
    matmul(inverse, &m)
}
pub fn invert_thin(dx: f64, k0: &Matrix, ki: f64, d: f64, identity: &Matrix) -> (Matrix, Matrix) {
    let m = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (1. - d / 2. + d * d / 6.) * identity[i][j] + (0.5 * dx - dx * dx / 6. * ki) * k0[i][j]
        })
    });
    (m, imatrix_4(&m))
}
pub fn source_thin(inverse: &Matrix, dx: f64, j: &Stokes, j1: &Stokes, ki: f64) -> Stokes {
    let source = std::array::from_fn(|i| {
        (0.5 * dx * j[i] - dx * dx / 6. * ki * j[i])
            + (0.5 * j1[i] * dx - dx * dx / 3. * ki * j1[i])
    });
    matvec(inverse, &source)
}
pub fn propagation_thin(
    inverse: &Matrix,
    dx: f64,
    ki: f64,
    k1: &Matrix,
    identity: &Matrix,
) -> Matrix {
    let m = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            identity[i][j] * (1. - 0.5 * dx * ki + dx * dx / 6. * ki * ki)
                - (0.5 * dx - dx * dx / 3.) * k1[i][j]
        })
    });
    matmul(inverse, &m)
}
