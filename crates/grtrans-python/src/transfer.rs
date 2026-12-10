//! Python adapters for the transfer equation and the single-interval operators.
mod session;
use grtrans_transfer::{
    self as rt,
    delo::{self, Matrix, Stokes},
    lsoda,
};
use numpy::{
    ndarray::{Array3, ShapeBuilder},
    IntoPyArray, PyArray3, PyReadonlyArray2,
};
use pyo3::{exceptions::PyValueError, prelude::*};

#[pyfunction]
fn _opacity<'py>(
    py: Python<'py>,
    a: PyReadonlyArray2<'py, f64>,
    p: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray3<f64>>> {
    let (a, p) = (a.as_array(), p.as_array());
    if a.ncols() != 4 || p.dim() != (a.nrows(), 3) {
        return Err(PyValueError::new_err(
            "expected absorption (N,4) and rotation (N,3)",
        ));
    }
    let mut out = Array3::zeros((a.nrows(), 4, 4).f());
    for n in 0..a.nrows() {
        let aa: [f64; 4] = std::array::from_fn(|i| a[[n, i]]);
        let pp: [f64; 3] = std::array::from_fn(|i| p[[n, i]]);
        let m = rt::opacity_matrix(&aa, &pp);
        for (i, row) in m.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                out[[n, i, j]] = *v;
            }
        }
    }
    Ok(out.into_pyarray(py))
}
#[pyfunction]
fn _calc_o(a: Stokes, rho: [f64; 3], dx: f64, identity: Matrix) -> [Matrix; 5] {
    let [mut m1, mut m2, mut m3, mut m4] = [[[0.; 4]; 4]; 4];
    let o = rt::calc_o(&a, &rho, dx, &identity, &mut m1, &mut m2, &mut m3, &mut m4);
    [o, m1, m2, m3, m4]
}
#[pyfunction]
fn _imatrix(a: Matrix) -> Matrix {
    rt::imatrix_4(&a)
}
#[pyfunction]
fn _invert_thin(dx: f64, k0: Matrix, ki: f64, delta: f64, identity: Matrix) -> (Matrix, Matrix) {
    delo::invert_thin(dx, &k0, ki, delta, &identity)
}
#[pyfunction]
fn _invert_thick(f: f64, g: f64, k: Matrix, identity: Matrix) -> (Matrix, Matrix) {
    delo::invert_thick(f, g, &k, &identity)
}
#[pyfunction]
fn _source_thin(inverse: Matrix, dx: f64, j: Stokes, j1: Stokes, ki: f64) -> Stokes {
    delo::source_thin(&inverse, dx, &j, &j1, ki)
}
#[pyfunction]
fn _source_thick(inverse: Matrix, f: f64, g: f64, s: Stokes, s1: Stokes) -> Stokes {
    delo::source_thick(&inverse, f, g, &s, &s1)
}
#[pyfunction]
fn _prop_thin(inverse: Matrix, dx: f64, ki: f64, k: Matrix, identity: Matrix) -> Matrix {
    delo::propagation_thin(&inverse, dx, ki, &k, &identity)
}
#[pyfunction]
fn _prop_thick(inverse: Matrix, e: f64, g: f64, k: Matrix, identity: Matrix) -> Matrix {
    delo::propagation_thick(&inverse, e, g, &k, &identity)
}
#[pyfunction]
fn _rhs(j: Stokes, k: [f64; 7], y: Stokes, spherical: bool) -> Stokes {
    if spherical {
        return lsoda::spherical_rhs(j, k, &y);
    }
    let m = rt::opacity_matrix(&k[..4], &k[4..]);
    std::array::from_fn(|i| j[i] - m[i].iter().zip(y).map(|(a, b)| a * b).sum::<f64>())
}
#[pyfunction]
fn _jac(j: Stokes, k: [f64; 7], y: Stokes, spherical: bool, old: bool) -> Matrix {
    if old {
        lsoda::spherical_jacobian_old(j, k, &y)
    } else if spherical {
        lsoda::spherical_jacobian(j, k, &y)
    } else {
        rt::opacity_matrix(&k[..4], &k[4..]).map(|row| row.map(|v| -v))
    }
}
#[pyfunction]
fn _scalar_rhs(j: f64, k: f64, y: f64) -> f64 {
    j - k * y
}
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    session::register(m)?;
    m.add_function(wrap_pyfunction!(_opacity, m)?)?;
    m.add_function(wrap_pyfunction!(_calc_o, m)?)?;
    m.add_function(wrap_pyfunction!(_imatrix, m)?)?;
    m.add_function(wrap_pyfunction!(_invert_thin, m)?)?;
    m.add_function(wrap_pyfunction!(_invert_thick, m)?)?;
    m.add_function(wrap_pyfunction!(_source_thin, m)?)?;
    m.add_function(wrap_pyfunction!(_source_thick, m)?)?;
    m.add_function(wrap_pyfunction!(_prop_thin, m)?)?;
    m.add_function(wrap_pyfunction!(_prop_thick, m)?)?;
    m.add_function(wrap_pyfunction!(_rhs, m)?)?;
    m.add_function(wrap_pyfunction!(_jac, m)?)?;
    m.add_function(wrap_pyfunction!(_scalar_rhs, m)?)?;
    Ok(())
}
