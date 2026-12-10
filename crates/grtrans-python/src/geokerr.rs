//! Numeric entry points for the original class_geokerr Python array interface.
use grtrans_geodesics::geokerr::{geokerr, initialize_camera_geokerr};
use numpy::IntoPyArray;
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};

/// Read the upstream STANDARD=99 dialogue without borrowing Python array buffers.
#[pyfunction]
pub fn _geokerr_prompt<'py>(
    py: Python<'py>,
    bounds: [f64; 4],
    rcut: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let camera = py.detach(|| {
        grtrans_geodesics::geokerr::prompt::prompt_camera(
            std::io::stdin().lock(),
            std::io::stdout().lock(),
            bounds,
            rcut,
        )
    })?;
    let d = PyDict::new(py);
    d.set_item("standard", 1)?;
    d.set_item("avals", camera.bounds)?;
    d.set_item("rcut", camera.rcut)?;
    d.set_item("nrotype", camera.nrotype)?;
    d.set_item("n", camera.dimensions)?;
    d.set_item("a", camera.spin)?;
    d.set_item("mu0", camera.mu0)?;
    Ok(d)
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn _geokerr_pixel<'py>(
    py: Python<'py>,
    standard: i32,
    a1: f64,
    a2: f64,
    b1: f64,
    b2: f64,
    rcut: f64,
    nrotype: i32,
    nro: usize,
    nphi: usize,
    nup: usize,
    uout: f64,
    mu0: f64,
    a: f64,
) -> PyResult<Bound<'py, PyDict>> {
    if !matches!(standard, 1 | 2)
        || !matches!(nrotype, 1 | 2)
        || nro == 0
        || nphi == 0
        || nup == 0
        || nro.checked_mul(nphi).is_none()
        || !(-1. ..=1.).contains(&a)
        || !(-1. ..=1.).contains(&mu0)
    {
        return Err(PyValueError::new_err(
            "invalid geokerr camera dimensions, mode, spin or inclination",
        ));
    }
    let (u0, offset, p) = initialize_camera_geokerr(
        standard, a1, a2, b1, b2, rcut, nrotype, nro, nphi, nup, uout, mu0, a,
    );
    let d = PyDict::new(py);
    d.set_item("u0", u0)?;
    d.set_item("offset", offset)?;
    macro_rules! column {
        ($name:literal,$field:ident) => {
            d.set_item(
                $name,
                p.iter()
                    .map(|v| v.$field)
                    .collect::<Vec<_>>()
                    .into_pyarray(py),
            )?;
        };
    }
    column!("aarr", alpha);
    column!("barr", beta);
    column!("q2arr", q2);
    column!("larr", l);
    column!("ufarr", uf);
    column!("mufarr", muf);
    column!("suarr", su);
    column!("smarr", sm);
    column!("tpmarr", tpm);
    column!("tprarr", tpr);
    Ok(d)
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn _geokerr_path<'py>(
    py: Python<'py>,
    u0: f64,
    uf: f64,
    uout: f64,
    mu0: f64,
    muf: f64,
    a: f64,
    l: f64,
    q2: f64,
    alpha: f64,
    beta: f64,
    tpm: i32,
    tpr: i32,
    su: f64,
    sm: f64,
    nup: usize,
    offset: f64,
    phit: i32,
    usegeor: i32,
    mufill: i32,
    kext: usize,
    next: usize,
) -> PyResult<Bound<'py, PyDict>> {
    // The original Python driver allocates exactly nup samples when MUFILL is
    // disabled, even if it still supplies nonzero extra-point parameters.
    let (kext, next) = if mufill == 0 { (0, 0) } else { (kext, next) };
    if nup == 0
        || next < kext.saturating_mul(2)
        || (mufill != 0 && next == 0)
        || nup.checked_add(next).is_none()
    {
        return Err(PyValueError::new_err(
            "invalid geokerr sample or turning-point fill dimensions",
        ));
    }
    let r = geokerr(
        u0,
        uf,
        uout,
        mu0,
        muf,
        a,
        l,
        q2,
        alpha,
        beta,
        tpm,
        tpr,
        su,
        sm,
        nup,
        offset,
        phit != 0,
        usegeor != 0,
        mufill != 0,
        kext,
        next,
    );
    let d = PyDict::new(py);
    d.set_item("ncase", r.ncase)?;
    d.set_item("u", r.ufi.into_pyarray(py))?;
    d.set_item("mu", r.mufi.into_pyarray(py))?;
    d.set_item("lam", r.lambdai.into_pyarray(py))?;
    d.set_item("dt", r.dti.into_pyarray(py))?;
    d.set_item("dphi", r.dphi.into_pyarray(py))?;
    d.set_item("tpmi", r.tpmi.into_pyarray(py))?;
    d.set_item("tpri", r.tpri.into_pyarray(py))?;
    Ok(d)
}
