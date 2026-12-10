//! Adapters for the original polsynchemis extension's numerical routines.
use grtrans_physics::{
    binned::GammaBins,
    polsynch::{self as pol, PowerLawTables},
};
use numpy::{
    ndarray::{Array2, ShapeBuilder},
    IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2,
};
use pyo3::{exceptions::PyValueError, prelude::*};
type Array<'py> = PyReadonlyArray1<'py, f64>;
type IndexArray<'py> = Bound<'py, PyArray1<i32>>;
type Coefficients<'py> = Bound<'py, PyArray2<f64>>;

fn matrix<'py>(py: Python<'py>, rows: &[[f64; 11]]) -> Coefficients<'py> {
    Array2::from_shape_fn((rows.len(), 11).f(), |(i, j)| rows[i][j]).into_pyarray(py)
}

#[pyfunction]
fn _synch_tables<'py>(py: Python<'py>) -> Vec<Bound<'py, PyArray1<f64>>> {
    let t = pol::tables().view();
    [
        t.gxvals, t.gyvals, t.xvals, t.yavals, t.ypvals, t.yvvals, t.yapvals, t.yavvals,
    ]
    .iter()
    .map(|s| s.to_vec().into_pyarray(py))
    .collect()
}
#[pyfunction]
fn _gxp_indices<'py>(
    py: Python<'py>,
    x: Array<'py>,
    p: Array<'py>,
    grid: Array<'py>,
) -> PyResult<(IndexArray<'py>, IndexArray<'py>)> {
    let (x, p, g) = (x.as_slice()?, p.as_slice()?, grid.as_slice()?);
    if x.len() != p.len() || g.len() < 2 {
        return Err(PyValueError::new_err(
            "expected one p per x and at least two grid points",
        ));
    }
    let (ix, iy): (Vec<_>, Vec<_>) = x
        .iter()
        .zip(p)
        .map(|(&x, &p)| {
            let (i, j) = pol::find_inds_gxp(x, p, g);
            (i as i32, j as i32)
        })
        .unzip();
    Ok((ix.into_pyarray(py), iy.into_pyarray(py)))
}

#[pyfunction]
fn _gxp_interp<'py>(
    py: Python<'py>,
    x: Array<'py>,
    ix: PyReadonlyArray1<'py, i32>,
    iy: PyReadonlyArray1<'py, i32>,
    grid: Array<'py>,
    values: Array<'py>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (x, ix, iy, grid, values) = (
        x.as_slice()?,
        ix.as_slice()?,
        iy.as_slice()?,
        grid.as_slice()?,
        values.as_slice()?,
    );
    if ix.len() != x.len() || iy.len() != x.len() {
        return Err(PyValueError::new_err("table indices must match x"));
    }
    let mut result = Vec::with_capacity(x.len());
    for ((&x, &i), &j) in x.iter().zip(ix).zip(iy) {
        if i < 1
            || i as usize >= grid.len()
            || j < 0
            || (j as usize)
                .checked_mul(grid.len())
                .and_then(|a| a.checked_add(i as usize))
                .is_none_or(|k| k >= values.len())
        {
            return Err(PyValueError::new_err(
                "interpolation indices outside supplied tables",
            ));
        }
        result.push(pol::interp_gxp(x, i as usize, j as usize, grid, values));
    }
    Ok(result.into_pyarray(py))
}
#[pyfunction]
fn _powerlaw<'py>(
    py: Python<'py>,
    polarized: bool,
    samples: [Array<'py>; 6],
    gmax: f64,
    tables: [Array<'py>; 8],
) -> PyResult<Coefficients<'py>> {
    let [nu, n, b, th, p, gmin] = &samples;
    let (nu, n, b, th, p, gmin) = (
        nu.as_slice()?,
        n.as_slice()?,
        b.as_slice()?,
        th.as_slice()?,
        p.as_slice()?,
        gmin.as_slice()?,
    );
    if [n, b, th, p, gmin].iter().any(|a| a.len() != nu.len()) {
        return Err(PyValueError::new_err(
            "plasma arrays must have the same number of samples",
        ));
    }
    let [gx, gy, x, ya, yp, yv, yap, yav] = &tables;
    let t = PowerLawTables {
        gxvals: gx.as_slice()?,
        gyvals: gy.as_slice()?,
        xvals: x.as_slice()?,
        yavals: ya.as_slice()?,
        ypvals: yp.as_slice()?,
        yvvals: yv.as_slice()?,
        yapvals: yap.as_slice()?,
        yavvals: yav.as_slice()?,
    };
    let tables_per_grid = 1 + p
        .iter()
        .map(|v| {
            if *v <= 3.2 {
                0
            } else if *v < 5. {
                1
            } else {
                2
            }
        })
        .max()
        .unwrap_or(0);
    let enough =
        |grid: &[f64], v: &[f64]| grid.len() >= 2 && v.len() / grid.len() >= tables_per_grid;
    if !enough(t.gxvals, t.gyvals)
        || !enough(t.xvals, t.yavals)
        || (polarized
            && [t.ypvals, t.yvvals, t.yapvals, t.yavvals]
                .iter()
                .any(|v| !enough(t.xvals, v)))
    {
        return Err(PyValueError::new_err(
            "power-law tables are uninitialized or too short",
        ));
    }
    let solve = if polarized {
        pol::polsynchpl_with_tables
    } else {
        pol::synchpl_with_tables
    };
    Ok(matrix(py, &solve(&t, nu, n, b, th, p, gmin, gmax)))
}
#[pyfunction]
fn _synch_thermal<'py>(
    py: Python<'py>,
    mode: &str,
    plasma: [Array<'py>; 4],
    angle: Option<Array<'py>>,
) -> PyResult<Coefficients<'py>> {
    let [nu, n, b, t] = &plasma;
    let (nu, n, b, t) = (nu.as_slice()?, n.as_slice()?, b.as_slice()?, t.as_slice()?);
    let angle = angle.as_ref().map(|v| v.as_slice()).transpose()?;
    if [n, b, t].iter().any(|v| v.len() != nu.len()) || angle.is_some_and(|v| v.len() != nu.len()) {
        return Err(PyValueError::new_err(
            "plasma arrays must have the same number of samples",
        ));
    }
    let rows = match (mode, angle) {
        ("polsynchth", Some(a)) => pol::polsynchth(nu, n, b, t, a),
        ("sympolemisth", Some(a)) => pol::sympolemisth(nu, n, b, t, a),
        ("synchemis", None) => pol::synchemis(nu, n, b, t),
        ("synchemisnoabs", None) => {
            let mut v = pol::synchemis(nu, n, b, t);
            for r in &mut v {
                r[4..].fill(0.);
            }
            v
        }
        _ => {
            return Err(PyValueError::new_err(
                "invalid thermal coefficient arguments",
            ))
        }
    };
    Ok(matrix(py, &rows))
}
#[pyfunction]
fn _bnu<'py>(
    py: Python<'py>,
    t: Array<'py>,
    nu: Array<'py>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (t, nu) = (t.as_slice()?, nu.as_slice()?);
    if t.len() != nu.len() {
        return Err(PyValueError::new_err(
            "temperature and frequency lengths differ",
        ));
    }
    Ok(t.iter()
        .zip(nu)
        .map(|(t, nu)| pol::planck_at(*t, *nu))
        .collect::<Vec<_>>()
        .into_pyarray(py))
}
#[pyfunction]
fn _synch_bins<'py>(
    py: Python<'py>,
    nu: Array<'py>,
    density: PyReadonlyArray2<'py, f64>,
    b: Array<'py>,
    angle: Array<'py>,
    centers: Array<'py>,
    widths: Array<'py>,
) -> PyResult<Coefficients<'py>> {
    let (nu, b, a, centers) = (
        nu.as_slice()?,
        b.as_slice()?,
        angle.as_slice()?,
        centers.as_slice()?,
    );
    let spectrum = density.as_array();
    if (nu.len(), centers.len()) != spectrum.dim() || b.len() != nu.len() || a.len() != nu.len() {
        return Err(PyValueError::new_err(
            "spectrum must have one row per sample and one column per electron bin",
        ));
    }
    let bins = GammaBins::from_centers_and_widths(centers, widths.as_slice()?)
        .map_err(PyValueError::new_err)?;
    let mut rows = vec![[0.; 11]; nu.len()];
    for (i, row) in spectrum.outer_iter().enumerate() {
        let density = row
            .as_slice()
            .ok_or_else(|| PyValueError::new_err("spectrum requires contiguous rows"))?;
        (rows[i][0], rows[i][4]) = bins.coefficients(nu[i], b[i], a[i], density);
    }
    Ok(matrix(py, &rows))
}
pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_synch_tables, m)?)?;
    m.add_function(wrap_pyfunction!(_gxp_indices, m)?)?;
    m.add_function(wrap_pyfunction!(_gxp_interp, m)?)?;
    m.add_function(wrap_pyfunction!(_powerlaw, m)?)?;
    m.add_function(wrap_pyfunction!(_synch_thermal, m)?)?;
    m.add_function(wrap_pyfunction!(_bnu, m)?)?;
    m.add_function(wrap_pyfunction!(_synch_bins, m)?)?;
    Ok(())
}
