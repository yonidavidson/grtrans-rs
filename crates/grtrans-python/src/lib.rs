//! Python bindings for grtrans-rs (PyO3).
//!
//! Exposes the keyword camera and low-level geodesic API. The packaged
//! pgrtrans module also provides the positional upstream batch interface.
//!
//! Build with maturin:
//! ```bash
//! maturin develop -m crates/grtrans-python/Cargo.toml
//! ```

mod electrons;
mod geokerr;
mod synchrotron;
mod transfer;
use geokerr::{_geokerr_path, _geokerr_pixel, _geokerr_prompt};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArray3, PyArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

type ImageArrays<'py> = (
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray3<f64>>,
    Bound<'py, PyArray1<f64>>,
);

type RayArrays<'py> = (
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<f64>>,
);

/// grtrans-rs version string.
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

fn f64_kw(kw: &Bound<'_, PyDict>, key: &str, default: f64) -> PyResult<f64> {
    match kw.get_item(key)? {
        Some(v) => v.extract::<f64>(),
        None => Ok(default),
    }
}

fn i64_kw(kw: &Bound<'_, PyDict>, key: &str, default: i64) -> PyResult<i64> {
    match kw.get_item(key)? {
        Some(v) => v.extract::<i64>(),
        None => Ok(default),
    }
}

fn i32_kw(kw: &Bound<'_, PyDict>, key: &str, default: i32) -> PyResult<i32> {
    match kw.get_item(key)? {
        Some(v) => v.extract::<i32>(),
        None => Ok(default),
    }
}

fn str_kw(kw: &Bound<'_, PyDict>, key: &str, default: &str) -> PyResult<String> {
    match kw.get_item(key)? {
        Some(v) => v.extract::<String>(),
        None => Ok(default.to_string()),
    }
}

fn bool_kw(kw: &Bound<'_, PyDict>, key: &str, default: bool) -> PyResult<bool> {
    match kw.get_item(key)? {
        Some(v) => v.extract::<bool>(),
        None => Ok(default),
    }
}

fn vec3_kw(kw: &Bound<'_, PyDict>, key: &str, default: [i64; 3]) -> PyResult<[i64; 3]> {
    match kw.get_item(key)? {
        Some(v) => {
            let v: Vec<i64> = v.extract()?;
            if v.len() != 3 {
                return Err(PyValueError::new_err(format!("{key} must have 3 values")));
            }
            Ok([v[0], v[1], v[2]])
        }
        None => Ok(default),
    }
}

fn vec4_kw(kw: &Bound<'_, PyDict>, key: &str, default: [f64; 4]) -> PyResult<[f64; 4]> {
    match kw.get_item(key)? {
        Some(v) => {
            let v: Vec<f64> = v.extract()?;
            if v.len() != 4 {
                return Err(PyValueError::new_err(format!("{key} must have 4 values")));
            }
            Ok([v[0], v[1], v[2], v[3]])
        }
        None => Ok(default),
    }
}

/// Build the input deck from keyword arguments (same names as
/// `grtrans_batch.grtrans_inputs`).
fn inputs_from_kwargs(kw: &Bound<'_, PyDict>) -> PyResult<grtrans::inputs::Inputs> {
    let mut inp = grtrans::inputs::Inputs::default();
    inp.standard = i32_kw(kw, "standard", inp.standard)?;
    inp.mumin = f64_kw(kw, "mumin", inp.mumin)?;
    inp.mumax = f64_kw(kw, "mumax", inp.mumax)?;
    inp.nmu = i64_kw(kw, "nmu", inp.nmu)?;
    inp.phi0 = f64_kw(kw, "phi0", inp.phi0)?;
    inp.spin = f64_kw(kw, "spin", inp.spin)?;
    inp.uout = f64_kw(kw, "uout", inp.uout)?;
    inp.uin = f64_kw(kw, "uin", inp.uin)?;
    inp.rcut = f64_kw(kw, "rcut", inp.rcut)?;
    inp.nrotype = i32_kw(kw, "nrotype", inp.nrotype)?;
    inp.gridvals = vec4_kw(kw, "gridvals", inp.gridvals)?;
    inp.nn = vec3_kw(kw, "nn", inp.nn)?;
    inp.i1 = i64_kw(kw, "i1", inp.i1)?;
    inp.i2 = i64_kw(kw, "i2", inp.i2)?;
    inp.extra = i32_kw(kw, "extra", inp.extra)?;
    inp.debug = i32_kw(kw, "debug", inp.debug)?;
    inp.fname = str_kw(kw, "fname", &inp.fname)?;
    inp.dt = f64_kw(kw, "dt", inp.dt)?;
    inp.nt = i64_kw(kw, "nt", inp.nt)?;
    inp.nload = i64_kw(kw, "nload", inp.nload)?;
    inp.findf = i64_kw(kw, "hindf", inp.findf)?;
    inp.findf = i64_kw(kw, "findf", inp.findf)?;
    inp.fnt = i64_kw(kw, "hnt", inp.fnt)?;
    inp.fnt = i64_kw(kw, "fnt", inp.fnt)?;
    inp.nmdot = i64_kw(kw, "nmdot", inp.nmdot)?;
    inp.mdotmin = f64_kw(kw, "mdotmin", inp.mdotmin)?;
    inp.mdotmax = f64_kw(kw, "mdotmax", inp.mdotmax)?;
    if let Some(flags) = kw.get_item("epcoefindx")?.or(kw.get_item("coefindx")?) {
        let flags: Vec<i64> = flags.extract()?;
        inp.coefindx = flags
            .try_into()
            .map_err(|_| PyValueError::new_err("coefindx must have 7 values"))?;
    }
    inp.ename = str_kw(kw, "ename", &inp.ename)?;
    inp.mbh = f64_kw(kw, "mbh", inp.mbh)?;
    inp.nfreq = i64_kw(kw, "nfreq", inp.nfreq)?;
    inp.fmin = f64_kw(kw, "fmin", inp.fmin)?;
    inp.fmax = f64_kw(kw, "fmax", inp.fmax)?;
    inp.muval = f64_kw(kw, "muval", inp.muval)?;
    inp.gmin = f64_kw(kw, "gmin", inp.gmin)?;
    inp.gmax = f64_kw(kw, "gmax", inp.gmax)?;
    inp.p1 = f64_kw(kw, "p1", inp.p1)?;
    inp.p2 = f64_kw(kw, "p2", inp.p2)?;
    inp.jetalpha = f64_kw(kw, "jetalpha", inp.jetalpha)?;
    inp.stype = str_kw(kw, "stype", &inp.stype)?;
    inp.use_geokerr = bool_kw(kw, "use_geokerr", inp.use_geokerr)?;
    inp.nvals = i64_kw(kw, "nvals", inp.nvals)?;
    inp.iname = str_kw(kw, "iname", &inp.iname)?;
    inp.cflag = i32_kw(kw, "cflag", inp.cflag)?;
    inp.fdfile = str_kw(kw, "jdfile", &inp.fdfile)?;
    inp.fdfile = str_kw(kw, "dfile", &inp.fdfile)?;
    inp.fdfile = str_kw(kw, "hdfile", &inp.fdfile)?;
    inp.fdfile = str_kw(kw, "fdfile", &inp.fdfile)?;
    inp.fhfile = str_kw(kw, "hfile", &inp.fhfile)?;
    inp.fhfile = str_kw(kw, "hhfile", &inp.fhfile)?;
    inp.fhfile = str_kw(kw, "fhfile", &inp.fhfile)?;
    inp.fsim = str_kw(kw, "fsim", &inp.fsim)?;
    inp.fmdot = f64_kw(kw, "tmdot", inp.fmdot)?;
    inp.fmdot = f64_kw(kw, "fmdot", inp.fmdot)?;
    inp.ftscl = f64_kw(kw, "ntscl", inp.ftscl)?;
    inp.ftscl = f64_kw(kw, "ftscl", inp.ftscl)?;
    inp.fscalefac = f64_kw(kw, "fscalefac", inp.fscalefac)?;
    inp.frscl = f64_kw(kw, "nrscl", inp.frscl)?;
    inp.frscl = f64_kw(kw, "frscl", inp.frscl)?;
    inp.sigcut = f64_kw(kw, "sigcut", inp.sigcut)?;
    inp.delta = f64_kw(kw, "delta", inp.delta)?;
    inp.nweights = i64_kw(kw, "nweights", inp.nweights)?;
    inp.fgfile = str_kw(kw, "fgfile", &inp.fgfile)?;
    inp.fnfiles = i64_kw(kw, "fnfiles", inp.fnfiles)?;
    inp.fjonfix = i64_kw(kw, "fjonfix", inp.fjonfix)?;
    inp.foffset = i64_kw(kw, "foffset", inp.foffset)?;
    inp.fdindf = i64_kw(kw, "fdindf", inp.fdindf)?;
    inp.fmagcrit = i64_kw(kw, "fmagcrit", inp.fmagcrit)?;
    inp.fnw = i64_kw(kw, "pnw", inp.fnw)?;
    inp.fnw = i64_kw(kw, "fnw", inp.fnw)?;
    inp.fwmin = f64_kw(kw, "pwmin", inp.fwmin)?;
    inp.fwmin = f64_kw(kw, "fwmin", inp.fwmin)?;
    inp.fwmax = f64_kw(kw, "pwmax", inp.fwmax)?;
    inp.fwmax = f64_kw(kw, "fwmax", inp.fwmax)?;
    inp.fnfreq_tab = i64_kw(kw, "pnfreq_tab", inp.fnfreq_tab)?;
    inp.fnfreq_tab = i64_kw(kw, "fnfreq_tab", inp.fnfreq_tab)?;
    inp.ffmin = f64_kw(kw, "pfmin", inp.ffmin)?;
    inp.ffmin = f64_kw(kw, "ffmin", inp.ffmin)?;
    inp.ffmax = f64_kw(kw, "pfmax", inp.ffmax)?;
    inp.ffmax = f64_kw(kw, "ffmax", inp.ffmax)?;
    inp.frmax = f64_kw(kw, "prmax", inp.frmax)?;
    inp.frmax = f64_kw(kw, "frmax", inp.frmax)?;
    inp.fnr = i64_kw(kw, "pnr", inp.fnr)?;
    inp.fnr = i64_kw(kw, "fnr", inp.fnr)?;
    inp.fsigt = f64_kw(kw, "psigt", inp.fsigt)?;
    inp.fsigt = f64_kw(kw, "fsigt", inp.fsigt)?;
    inp.ffcol = f64_kw(kw, "pfcol", inp.ffcol)?;
    inp.ffcol = f64_kw(kw, "ffcol", inp.ffcol)?;
    inp.frspot = f64_kw(kw, "hrspot", inp.frspot)?;
    inp.frspot = f64_kw(kw, "frspot", inp.frspot)?;
    inp.fr0spot = f64_kw(kw, "hr0spot", inp.fr0spot)?;
    inp.fr0spot = f64_kw(kw, "fr0spot", inp.fr0spot)?;
    inp.fn0spot = f64_kw(kw, "hn0spot", inp.fn0spot)?;
    inp.fn0spot = f64_kw(kw, "fn0spot", inp.fn0spot)?;
    inp.fnscl = f64_kw(kw, "snscl", inp.fnscl)?;
    inp.fnscl = f64_kw(kw, "fnscl", inp.fnscl)?;
    inp.fnnthscl = f64_kw(kw, "snnthscl", inp.fnnthscl)?;
    inp.fnnthscl = f64_kw(kw, "fnnthscl", inp.fnnthscl)?;
    inp.fnnthp = f64_kw(kw, "snnthp", inp.fnnthp)?;
    inp.fnnthp = f64_kw(kw, "fnnthp", inp.fnnthp)?;
    inp.fbeta = f64_kw(kw, "sbeta", inp.fbeta)?;
    inp.fbeta = f64_kw(kw, "fbeta", inp.fbeta)?;
    inp.fbl06 = i64_kw(kw, "sbl06", inp.fbl06)?;
    inp.fbl06 = i64_kw(kw, "fbl06", inp.fbl06)?;
    inp.fnp = f64_kw(kw, "snp", inp.fnp)?;
    inp.fnp = f64_kw(kw, "fnp", inp.fnp)?;
    inp.ftp = f64_kw(kw, "snt", inp.ftp)?;
    inp.ftp = f64_kw(kw, "ftp", inp.ftp)?;
    inp.frin = f64_kw(kw, "srin", inp.frin)?;
    inp.frin = f64_kw(kw, "frin", inp.frin)?;
    inp.frout = f64_kw(kw, "srout", inp.frout)?;
    inp.frout = f64_kw(kw, "frout", inp.frout)?;
    inp.fthin = f64_kw(kw, "sthin", inp.fthin)?;
    inp.fthin = f64_kw(kw, "fthin", inp.fthin)?;
    inp.fthout = f64_kw(kw, "sthout", inp.fthout)?;
    inp.fthout = f64_kw(kw, "fthout", inp.fthout)?;
    inp.fphiin = f64_kw(kw, "sphiin", inp.fphiin)?;
    inp.fphiin = f64_kw(kw, "fphiin", inp.fphiin)?;
    inp.fphiout = f64_kw(kw, "sphiout", inp.fphiout)?;
    inp.fphiout = f64_kw(kw, "fphiout", inp.fphiout)?;
    if let Some(args) = kw.get_item("epotherargs")? {
        inp.epotherargs = Some(args.extract()?);
    }
    if let Some(n) = kw.get_item("nepotherargs")? {
        let n: usize = n.extract()?;
        if inp.epotherargs.as_ref().map(Vec::len) != Some(n) {
            return Err(PyValueError::new_err(
                "nepotherargs must equal the length of epotherargs",
            ));
        }
    }
    Ok(inp)
}

/// Run a GRTRANS image calculation.
///
/// Keyword arguments match `grtrans_batch.grtrans_inputs` (e.g. `fname`,
/// `standard`, `spin`, `nn`, `gridvals`, `ename`, `nvals`, `nfreq`, `fmin`,
/// `fmax`, `mumin`, `mumax`, `nmu`, `uout`, `mbh`, `tmdot`, `jdfile`).
///
/// Returns `(ab, ivals, nu)`:
/// * `ab`: float64 array (npix, 2) pixel locations
/// * `ivals`: float64 array (npix, channels, nimages). With extra=1, channels
///   contains nvals Stokes values followed by 7 single-point or 19 integrated diagnostics.
/// * `nu`: float64 array (nimages,) observed frequencies
#[pyfunction]
#[pyo3(signature = (**kwargs))]
fn run_image<'py>(
    py: Python<'py>,
    kwargs: Option<&Bound<'py, PyDict>>,
) -> PyResult<ImageArrays<'py>> {
    let empty = PyDict::new(py);
    let kw = kwargs.unwrap_or(&empty);
    render(py, kw, false)
}

type CameraArrays<'py> = (
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray3<f64>>,
    Bound<'py, numpy::PyArray1<f64>>,
);

#[pyfunction]
fn _pgrtrans_camera<'py>(
    py: Python<'py>,
    parameters: &Bound<'py, PyDict>,
) -> PyResult<CameraArrays<'py>> {
    render(py, parameters, true)
}

fn render<'py>(
    py: Python<'py>,
    kw: &Bound<'py, PyDict>,
    upstream: bool,
) -> PyResult<CameraArrays<'py>> {
    let mut inp = inputs_from_kwargs(kw)?;
    if upstream {
        inp.apply_fortran_fluid_string_width();
    }
    let output = str_kw(kw, "outfile", "")?;
    let images = py
        .detach(|| grtrans::run::try_run(&inp))
        .map_err(PyValueError::new_err)?;
    if images.is_empty() {
        return Err(PyValueError::new_err("no images produced"));
    }
    if !output.trim_end().is_empty() {
        let path = std::path::Path::new(output.trim_end());
        if inp.cflag == 1 {
            grtrans::fits::write_fits(&images, &inp, path)?;
        } else {
            grtrans::run::write_binary(&images, path)?;
        }
    }
    let npix = images[0].nx * images[0].ny;
    let nvals = images[0].nvals;
    let nimg = images.len();
    let mut ab = vec![0.0f64; npix * 2];
    let mut ivals = vec![0.0f64; npix * nvals * nimg];
    let coords = if upstream {
        &images[0]
    } else {
        &images[nimg - 1]
    };
    for (i, point) in coords.ab.iter().enumerate() {
        ab[i * 2] = f64::from(point[0]);
        ab[i * 2 + 1] = f64::from(point[1]);
    }
    let nu: Vec<f64> = if upstream {
        grtrans::inputs::freqs(&inp)
    } else {
        images.iter().map(|img| img.nu).collect()
    };
    for (k, img) in images.iter().enumerate() {
        for i in 0..npix {
            for q in 0..nvals {
                ivals[(i * nvals + q) * nimg + k] = img.ivals[i * nvals + q] as f64;
            }
        }
    }
    let ab = ab.into_pyarray(py).reshape([npix, 2])?;
    let ivals = ivals.into_pyarray(py).reshape([npix, nvals, nimg])?;
    let nu = nu.into_pyarray(py);
    Ok((ab, ivals, nu))
}

/// Trace a single geodesic ray (low-level helper for tests and debugging).
///
/// Returns `(x, k, lambda)` with `x` the BL coordinates (npts, 4),
/// `k` the covariant wave vector (npts, 4), `lambda` the affine parameter.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (alpha, beta, mu0, spin, standard=1, uout=0.01, nup=400))]
fn geodesic_ray<'py>(
    py: Python<'py>,
    alpha: f64,
    beta: f64,
    mu0: f64,
    spin: f64,
    standard: i32,
    uout: f64,
    nup: usize,
) -> PyResult<RayArrays<'py>> {
    if !matches!(standard, 1 | 2) || nup == 0 {
        return Err(PyValueError::new_err(
            "geodesic_ray requires standard=1 or 2 and nup >= 1",
        ));
    }
    let args = grtrans_geodesics::rays::initialize_pixels(
        true, standard, mu0, -0.5, spin, uout, 1.0, 1.0, 2, alpha, alpha, beta, beta, 1, 1, nup,
    );
    let (ray, _status) = py.detach(|| grtrans_geodesics::rays::initialize_geodesic(&args, 0));
    let n = ray.npts;
    let mut x = vec![0.0f64; n * 4];
    let mut k = vec![0.0f64; n * 4];
    let mut lambda = vec![0.0f64; n];
    for i in 0..n {
        for c in 0..4 {
            x[i * 4 + c] = ray.x[i].data[c];
            k[i * 4 + c] = ray.k[i].data[c];
        }
        lambda[i] = ray.lambda[i];
    }
    let x = x.into_pyarray(py).reshape([n, 4])?;
    let k = k.into_pyarray(py).reshape([n, 4])?;
    let lambda = lambda.into_pyarray(py);
    Ok((x, k, lambda))
}

/// Return THICKDISK radial profiles and [radius, polar angle] diagnostic maps.
#[pyfunction]
#[pyo3(signature=(grid,dump_prefix,index,spin,jonfix=true,magnetic=false))]
fn thickdisk_diagnostics<'py>(
    py: Python<'py>,
    grid: &str,
    dump_prefix: &str,
    index: i32,
    spin: f64,
    jonfix: bool,
    magnetic: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let data = grtrans_physics::models::thickdisk::diagnostics::profiles(
        grid,
        dump_prefix,
        index,
        spin,
        jonfix,
        magnetic,
    )
    .map_err(PyValueError::new_err)?;
    let result = PyDict::new(py);
    for (key, values) in data.radial {
        result.set_item(key, values.into_pyarray(py))?;
    }
    for (key, rows) in data.polar {
        result.set_item(key, PyArray2::from_vec2(py, &rows)?)?;
    }
    Ok(result)
}

/// Return one jet and wind power per MB09 radial grid point.
#[pyfunction]
fn mb09_jet_wind_power(
    grid: &str,
    dump_prefix: &str,
    index: i32,
    spin: f64,
) -> PyResult<(Vec<f64>, Vec<f64>)> {
    grtrans_physics::models::mb09::jet_wind_power(grid, dump_prefix, index, spin)
        .map_err(PyValueError::new_err)
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    electrons::register(m)?;
    synchrotron::register(m)?;
    transfer::register(m)?;
    m.add_function(wrap_pyfunction!(_geokerr_prompt, m)?)?;
    m.add_function(wrap_pyfunction!(_geokerr_pixel, m)?)?;
    m.add_function(wrap_pyfunction!(_geokerr_path, m)?)?;
    m.add_function(wrap_pyfunction!(_pgrtrans_camera, m)?)?;
    m.add_function(wrap_pyfunction!(thickdisk_diagnostics, m)?)?;
    m.add_function(wrap_pyfunction!(mb09_jet_wind_power, m)?)?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(run_image, m)?)?;
    m.add_function(wrap_pyfunction!(geodesic_ray, m)?)?;
    Ok(())
}
