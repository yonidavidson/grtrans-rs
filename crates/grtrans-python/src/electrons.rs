//! Python array adapters for the original electron-distribution and SARIAF modules.
use grtrans_physics::{
    fluid::calc_gmin,
    maxwell::{calc_maxcomp, calc_maxjutt},
    models::sariaf::{sariaf_vals, SariafState},
};
use numpy::{
    ndarray::{Array2, ShapeBuilder},
    IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1,
};
use pyo3::{exceptions::PyValueError, prelude::*};
type Vector<'py, T> = Bound<'py, PyArray1<T>>;
#[pyfunction]
fn _calc_gmin<'py>(
    py: Python<'py>,
    p: f64,
    theta: PyReadonlyArray1<'py, f64>,
    etas: PyReadonlyArray1<'py, f64>,
) -> PyResult<(Vector<'py, f64>, Vector<'py, f64>)> {
    let (theta, etas) = (theta.as_slice()?, etas.as_slice()?);
    if theta.len() != etas.len() {
        return Err(PyValueError::new_err(
            "theta and etas must have the same number of samples",
        ));
    }
    let (gmin, fraction) = calc_gmin(p, theta, etas);
    Ok((gmin.into_pyarray(py), fraction.into_pyarray(py)))
}
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn _maxwell<'py>(
    py: Python<'py>,
    component: bool,
    nu: PyReadonlyArray1<'py, f64>,
    n: PyReadonlyArray1<'py, f64>,
    b: PyReadonlyArray1<'py, f64>,
    t: PyReadonlyArray1<'py, f64>,
    angle: PyReadonlyArray1<'py, f64>,
    args: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (nu, n, b, t, angle, args) = (
        nu.as_slice()?,
        n.as_slice()?,
        b.as_slice()?,
        t.as_slice()?,
        angle.as_slice()?,
        args.as_slice()?,
    );
    if [n.len(), b.len(), t.len(), angle.len()]
        .iter()
        .any(|&m| m != nu.len())
    {
        return Err(PyValueError::new_err(
            "frequency and plasma arrays must have the same number of samples",
        ));
    }
    if args.len() < if component { 2 } else { 1 } {
        return Err(PyValueError::new_err("missing Maxwellian arguments"));
    }
    let model = if component {
        calc_maxcomp
    } else {
        calc_maxjutt
    };
    let rows = model(nu, n, b, t, angle, args);
    let result = Array2::from_shape_fn((rows.len(), 11).f(), |(i, j)| rows[i][j]);
    Ok(result.into_pyarray(py))
}
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn _sariaf_vals<'py>(
    py: Python<'py>,
    a: f32,
    mu: PyReadonlyArray1<'py, f32>,
    u: PyReadonlyArray1<'py, f32>,
    n0: f32,
    t0: f32,
    nnth0: f32,
    pnth: f32,
    beta: f32,
    bl06: i32,
) -> PyResult<Vec<Vector<'py, f32>>> {
    let (mu, u) = (mu.as_slice()?, u.as_slice()?);
    if mu.len() != u.len() {
        return Err(PyValueError::new_err(
            "mu and riaf_u must have the same number of samples",
        ));
    }
    let state = SariafState {
        n0,
        t0,
        nnth0,
        pnth,
        beta,
        bl06,
    };
    let (n, t, b, vr, vth, omega, nth) = sariaf_vals(&state, a, u, mu);
    Ok([n, t, b, vr, vth, omega, nth]
        .into_iter()
        .map(|v| v.into_pyarray(py))
        .collect())
}
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_calc_gmin, m)?)?;
    m.add_function(wrap_pyfunction!(_maxwell, m)?)?;
    m.add_function(wrap_pyfunction!(_sariaf_vals, m)?)?;
    Ok(())
}
