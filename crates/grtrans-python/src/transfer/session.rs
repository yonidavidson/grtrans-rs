//! Array adapters shared by the standalone, stateful transfer entry points.
use grtrans_transfer::{self as rt, lsoda};
use numpy::{
    ndarray::{Array2, Array3, ShapeBuilder},
    IntoPyArray, PyArray2, PyArray3, PyReadonlyArray1, PyReadonlyArray2,
};
use pyo3::{exceptions::PyValueError, prelude::*};

type Array<'py> = Bound<'py, PyArray2<f64>>;
type Cube<'py> = Bound<'py, PyArray3<f64>>;
type SessionResult<'py> = (Array<'py>, usize, usize, [usize; 4], Option<usize>);

fn rows<const N: usize>(a: &PyReadonlyArray2<'_, f64>, len: usize) -> PyResult<Vec<[f64; N]>> {
    let a = a.as_array();
    if a.dim() != (len, N) || len == 0 {
        return Err(PyValueError::new_err(format!(
            "expected a nonempty ({len},{N}) coefficient array"
        )));
    }
    Ok(a.rows()
        .into_iter()
        .map(|r| std::array::from_fn(|i| r[i]))
        .collect())
}

fn intensity<'py, const N: usize>(py: Python<'py>, values: &[[f64; N]]) -> Array<'py> {
    Array2::from_shape_fn((N, values.len()).f(), |(i, n)| values[n][i]).into_pyarray(py)
}

fn result<'py, const N: usize>(py: Python<'py>, ray: lsoda::RayHistory<N>) -> SessionResult<'py> {
    (
        intensity(py, &ray.intensity),
        ray.first,
        ray.end,
        ray.stats,
        ray.interpolation_index,
    )
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn _lsoda_ray<'py>(
    py: Python<'py>,
    x: Vec<f64>,
    times: Vec<f64>,
    j: PyReadonlyArray2<'py, f64>,
    k: PyReadonlyArray2<'py, f64>,
    tau: Vec<f64>,
    spherical: bool,
    controls: (f64, f64, f64, usize, f64, usize),
) -> PyResult<SessionResult<'py>> {
    let n = x.len();
    if times.len() != n || tau.len() != n {
        return Err(PyValueError::new_err(
            "tau and distance must have the same length",
        ));
    }
    let (atol, rtol, hmax, max_steps, max_tau, empty_end) = controls;
    let options = lsoda::RayOptions {
        atol,
        rtol,
        hmax,
        max_steps: if max_steps == 0 { 500 } else { max_steps },
        max_tau,
        empty_end: Some(empty_end),
    };
    if j.as_array().ncols() == 1 {
        let j = rows::<1>(&j, n)?;
        let k: Vec<_> = rows::<1>(&k, n)?.into_iter().map(|v| [v]).collect();
        return Ok(result(
            py,
            lsoda::linear_ray(&x, &times, &j, &k, &tau, options),
        ));
    }
    let j = rows::<4>(&j, n)?;
    let k = rows::<7>(&k, n)?;
    let ray = if spherical {
        lsoda::spherical_ray(&x, &times, &j, &k, &tau, options)
    } else {
        let opacity: Vec<_> = k
            .iter()
            .map(|v| rt::opacity_matrix(&v[..4], &v[4..]))
            .collect();
        lsoda::linear_ray(&x, &times, &j, &opacity, &tau, options)
    };
    Ok(result(py, ray))
}

#[pyfunction]
fn _formal<'py>(
    py: Python<'py>,
    x: Vec<f64>,
    j: PyReadonlyArray2<'py, f64>,
    a: PyReadonlyArray2<'py, f64>,
    rho: PyReadonlyArray2<'py, f64>,
) -> PyResult<Array<'py>> {
    let n = x.len();
    let values = rt::radtrans_integrate_formal(&x, &rows(&j, n)?, &rows(&a, n)?, &rows(&rho, n)?);
    Ok(intensity(py, &values))
}

#[pyfunction]
fn _delo<'py>(
    py: Python<'py>,
    x: Vec<f64>,
    tau: Vec<f64>,
    j: PyReadonlyArray2<'py, f64>,
    a: PyReadonlyArray2<'py, f64>,
    rho: PyReadonlyArray2<'py, f64>,
    thin: f64,
) -> PyResult<(Array<'py>, Array<'py>, Cube<'py>, Cube<'py>)> {
    let n = x.len();
    if tau.len() != n || n == 0 {
        return Err(PyValueError::new_err(
            "expected matching nonempty distance and optical depth arrays",
        ));
    }
    let mut p = Array2::zeros((n - 1, 4).f());
    let mut q = Array3::zeros((n - 1, 4, 4).f());
    let mut inverse = q.clone();
    let values = rt::radtrans_integrate_delo_with_steps(
        &x,
        &tau,
        &rows(&j, n)?,
        &rows(&a, n)?,
        &rows(&rho, n)?,
        thin,
        |k, src, prop, inv| {
            for i in 0..4 {
                p[[k, i]] = src[i];
                for l in 0..4 {
                    q[[k, i, l]] = prop[i][l];
                    inverse[[k, i, l]] = inv[i][l];
                }
            }
        },
    );
    Ok((
        intensity(py, &values),
        p.into_pyarray(py),
        q.into_pyarray(py),
        inverse.into_pyarray(py),
    ))
}

#[pyfunction]
fn _quadrature(x: Vec<f64>, j: Vec<f64>, k: Vec<f64>, tau: Vec<f64>) -> PyResult<Vec<f64>> {
    if x.is_empty() || [j.len(), k.len(), tau.len()].iter().any(|&n| n != x.len()) {
        return Err(PyValueError::new_err(
            "expected matching nonempty scalar ray arrays",
        ));
    }
    Ok(rt::radtrans_integrate_quadrature(&x, &j, &k, &tau))
}

#[pyfunction]
fn _aux(
    ss: PyReadonlyArray1<'_, f64>,
    lam: f64,
    index: isize,
    j: PyReadonlyArray2<'_, f64>,
    k: PyReadonlyArray2<'_, f64>,
) -> PyResult<(Vec<f64>, Vec<f64>, isize)> {
    let ss = ss.as_slice()?;
    let n = ss.len();
    if n < 2 || j.as_array().nrows() != n || k.as_array().nrows() != n {
        return Err(PyValueError::new_err(
            "coefficient arrays must match the interpolation grid",
        ));
    }
    let bracket = grtrans_core::interpolate::hunt(ss, lam, index);
    if bracket <= 0 || bracket as usize >= n {
        return Err(PyValueError::new_err(
            "coordinate is outside the interpolation grid",
        ));
    }
    let b = bracket as usize;
    let w = (lam - ss[b - 1]) / (ss[b] - ss[b - 1]);
    let i = n - b;
    let next = (i + 1).min(n - 1);
    let interpolate = |a: PyReadonlyArray2<'_, f64>| {
        let a = a.as_array();
        (0..a.ncols())
            .map(|c| (1. - w) * a[[i, c]] + w * a[[next, c]])
            .collect()
    };
    Ok((interpolate(j), interpolate(k), bracket))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_lsoda_ray, m)?)?;
    m.add_function(wrap_pyfunction!(_formal, m)?)?;
    m.add_function(wrap_pyfunction!(_delo, m)?)?;
    m.add_function(wrap_pyfunction!(_quadrature, m)?)?;
    m.add_function(wrap_pyfunction!(_aux, m)?)?;
    Ok(())
}
