//! Per-ray driver: fluid, emissivity, transfer, output.
//!
//! Direct translation of `grtrans_driver.f90` (upstream GRTRANS).

use grtrans_core::chandra::{interp_chandra_tab24_f32, ChandraTableF32};
use grtrans_core::constants::{C2, G, MSUN};
use grtrans_core::kerr::{comoving_ortho_with_basis, ComovingBasis};
use grtrans_geodesics::rays::Ray;
use grtrans_physics::emissivity::{
    invariant_emis, invariant_emis_g2, rotate_emis, Emis, PlasmaInputs,
};
pub use grtrans_physics::fluid::SourceParams;
use grtrans_physics::fluid::{
    convert_fluid_vars, get_fluid_vars, initialize_fluid_model, Fluid, LoadedFluid,
};
use grtrans_transfer::{calc_opt_depth, integrate, Method};

/// Upstream `rad_trans` object (per-ray integration state).
pub struct RadTrans {
    pub method: Method,
    pub neq: usize,
    /// Original sample count, including points outside the integrated window.
    pub onpts: usize,
    pub npts: usize,
    /// Optional native tau/diagnostic channels, seven for a surface and nineteen for a volume.
    pub diagnostics: Vec<f64>,
    /// intensity array, row-major (neq x npts)
    pub i: Vec<f64>,
}

impl RadTrans {
    pub fn new(iname: &str, npts: usize, neq: usize) -> Self {
        Self::with_diagnostics(iname, npts, neq, false)
    }

    /// Initialize the same storage as Fortran `initialize_rad_trans`.
    pub fn with_diagnostics(iname: &str, npts: usize, neq: usize, extra: bool) -> Self {
        RadTrans {
            method: Method::from_name(iname),
            neq,
            onpts: npts,
            npts,
            diagnostics: vec![0.0; crate::diagnostics::count(extra, npts)],
            i: vec![0.0; neq * npts],
        }
    }
    /// Release allocated storage and reset the solver flag, retaining sample counts.
    pub fn release(&mut self) {
        self.i = Vec::new();
        self.diagnostics = Vec::new();
        self.method = Method::Lsoda;
    }

    /// Copy sampled emissivity into channel-major intensity storage. Native
    /// `grtrans_compute_intensity` leaves padding and extra channels untouched.
    pub fn copy_surface_intensity(&mut self, e: &Emis) {
        if e.npts == 0 || self.neq == 0 {
            return;
        }
        let stride = self.i.len() / self.neq;
        assert!(e.npts <= stride);
        for (q, destination) in self.i.chunks_exact_mut(stride).take(e.neq).enumerate() {
            for (value, sample) in destination
                .iter_mut()
                .zip(e.j.chunks_exact(e.neq).take(e.npts))
            {
                *value = sample[q];
            }
        }
    }
}

/// Convert sampled fluid primitives to CGS and assign the selected emissivity's inputs.
/// Source parameters receive the cutoffs and fractions computed for these samples.
pub fn convert_model(f: &Fluid, sp: &mut SourceParams, e: &mut Emis) -> Result<(), String> {
    let (ncgs, mut ncgsnth, bcgs, tcgs) = convert_fluid_vars(f, sp);
    sp.assign_plasma(&ncgs, &tcgs, &mut ncgsnth);
    let mut inputs = PlasmaInputs {
        density: &ncgs,
        nonthermal_density: &ncgsnth,
        field: &bcgs,
        temperature: &tcgs,
        ..Default::default()
    };
    if matches!(
        e.type_,
        grtrans_physics::emissivity::etype::EBINS
            | grtrans_physics::emissivity::etype::EHYBRIDTHBINS
    ) {
        e.electron_bins = Some(grtrans_physics::binned::GammaBins::new(
            f64::from(f.bingammamin),
            f64::from(f.bingammamax),
            f.nrelbin,
        )?);
        inputs.bin_density = f.bin_densities_cgs();
    }
    if e.type_ == grtrans_physics::emissivity::etype::EINTERP {
        // PHATDISK supplies the per-point flux table and frequency grid
        (inputs.spectral_flux, inputs.frequencies) = f.phatdisk_spectrum();
    }
    e.assign_plasma(inputs);
    Ok(())
}

/// Apply the native CPS80 surface polarization at one ray sample. Returns
/// sin(2ψ), cos(2ψ) and the emission cosine. A four-channel slice receives the
/// transformed Stokes emissivity. Scalar rays use only the geometric outputs.
pub fn transpol(
    ray: &Ray,
    point: usize,
    redshift: f64,
    stokes: &mut [f64],
    atmosphere: Option<&ChandraTableF32>,
) -> (f64, f64, f64) {
    let x = ray.x[point].data;
    let (sin, cos, mu) = grtrans_core::kerr::calc_polar_psi(
        x[1],
        x[2].cos(),
        ray.q2,
        ray.a,
        ray.alpha,
        ray.beta,
        redshift,
        ray.mu0,
        &ray.k[point],
    );
    if let [i, q, u, v] = stokes {
        let (intensity, polarization) = atmosphere.map_or_else(
            || interp_chandra_tab24_f32(mu as f32),
            |table| table.interpolate(mu as f32),
        );
        *i *= f64::from(intensity);
        *q = *i * cos * f64::from(polarization);
        *u = *i * sin * f64::from(polarization);
        *v = 0.;
    }
    (sin, cos, mu)
}

/// Options for tracing one ray.
#[derive(Clone, Debug)]
pub struct TraceOptions {
    pub ename: String,
    pub coefindx: [bool; 7],
    pub iname: String,
    pub nvals: usize,
    pub freqs: Vec<f64>,
    /// upstream `thin` (delo threshold)
    pub thin: f64,
    /// upstream integration tolerances
    pub hmax: f64,
    pub oatol: f64,
    pub ortol: f64,
    /// upstream `epotherargs` (MAXJUTT/MAXCOMP decomposition arguments)
    pub otherargs: Vec<f64>,
}

impl Default for TraceOptions {
    fn default() -> Self {
        TraceOptions {
            ename: "BB".to_string(),
            iname: "lsoda".to_string(),
            nvals: 1,
            freqs: Vec::new(),
            coefindx: [true; 7],
            thin: 1e-2,
            hmax: 0.1,
            oatol: 1e-8,
            otherargs: Vec::new(),
            ortol: 1e-6,
        }
    }
}

/// Return each frequency’s Stokes vector followed by the optional upstream
/// diagnostics (seven for a single point, nineteen for an integrated ray).
pub fn trace_ray(
    loaded: &mut LoadedFluid,
    ray: &Ray,
    status: i32,
    sp: &SourceParams,
    opts: &TraceOptions,
    extra: bool,
) -> Vec<f64> {
    trace_ray_with_diagnostics(
        loaded,
        ray,
        status,
        sp,
        opts,
        crate::diagnostics::count(extra, ray.npts),
        None,
        None,
    )
}

pub(crate) fn trace_ray_with_diagnostics(
    loaded: &mut LoadedFluid,
    ray: &Ray,
    status: i32,
    sp: &SourceParams,
    opts: &TraceOptions,
    nextra: usize,
    mut debug: Option<&mut String>,
    atmosphere: Option<&ChandraTableF32>,
) -> Vec<f64> {
    let nfreq = opts.freqs.len();
    let nvals = opts.nvals;
    let channels = nvals + nextra;
    let mut out = vec![0.0f64; nfreq * channels];
    if status != 1 || ray.npts == 0 {
        if let Some(text) = debug {
            crate::geodebug::geometry(text, ray, sp, 0.0);
        }
        return out;
    }
    let npts = ray.npts;
    let a = ray.a;
    let mut f = initialize_fluid_model(loaded, npts);
    let mut e = Emis::select(&opts.ename);
    e.otherargs = opts.otherargs.clone();
    get_fluid_vars(loaded, &ray.x, &ray.k, a, &mut f);
    // comoving orthonormal frame
    let mut u = f.u.clone();
    let mut b = f.b.clone();
    let mut kv = ray.k.clone();
    let mut s2xi = vec![0.0; npts];
    let mut c2xi = vec![0.0; npts];
    let mut ang = vec![0.0; npts];
    let mut rshift = vec![0.0; npts];
    let mut cosne = vec![0.0; npts];
    let mut basis = debug.as_ref().map(|_| vec![ComovingBasis::default(); npts]);
    for i in 0..npts {
        let co = comoving_ortho_with_basis(
            ray.x[i].data[1],
            ray.x[i].data[2],
            a,
            ray.alpha,
            ray.beta,
            ray.mu0,
            &mut u[i],
            &mut b[i],
            &mut kv[i],
            basis.as_mut().map(|v| &mut v[i]),
        );
        s2xi[i] = co.s2xi;
        c2xi[i] = co.c2xi;
        ang[i] = co.ang;
        rshift[i] = co.g;
        cosne[i] = co.cosne;
    }
    let mut r = RadTrans::with_diagnostics(&opts.iname, npts, nvals, nextra > 0);
    e.initialize(npts, &rshift, &ang, &cosne);
    let mut per_ray_source = sp.clone();
    convert_model(&f, &mut per_ray_source, &mut e).expect("validated fluid conversion");
    // emis_model for the power-law synchrotron
    if e.type_ == grtrans_physics::emissivity::etype::EPOLSYNCHPL
        || e.type_ == grtrans_physics::emissivity::etype::ESYNCHPL
        || e.type_ == grtrans_physics::emissivity::etype::EHYBRIDTHPL
        || e.type_ == grtrans_physics::emissivity::etype::EHYBRIDTH
        || e.type_ == grtrans_physics::emissivity::etype::EHYBRIDPL
    {
        let gmin = if sp.type_ != grtrans_physics::fluid::TAIL_SOURCE && sp.gmin.len() >= npts {
            // Explicit per-point cutoffs from Rust library callers take precedence.
            &sp.gmin[..npts]
        } else {
            &per_ray_source.gmin
        };
        e.set_synchpl_model(sp.p1, gmin, sp.gmax);
    }
    let lbh = G * sp.mbh * MSUN / C2;
    for k in 0..nfreq {
        let nu: Vec<f64> = rshift.iter().map(|g| opts.freqs[k] / g).collect();
        e.calc_emissivity_with_table(&nu, &opts.coefindx, atmosphere);
        let fac = if npts > 1 {
            let mut acc = 0.0;
            for i in 0..npts {
                acc += e.j[i * e.neq] * (ray.lambda[0] - ray.lambda[i]);
            }
            acc
        } else {
            e.j[0] / npts as f64
        };
        let mut debug_tau = None;
        if fac / 1e16 > 0.0 {
            // upstream rotates the emission/absorption frame for BOTH the
            // single-point and integrated paths (grtrans_driver.f90 line 201)
            if e.neq == 4 {
                rotate_emis(&mut e, &s2xi, &c2xi);
            }
            if npts != 1 {
                invariant_emis_g2(&mut e, &rshift);
                // scale emission close to 1 and put anu in cgs units
                for v in e.j.iter_mut() {
                    *v /= fac;
                }
                for v in e.kcoef.iter_mut() {
                    *v *= lbh;
                }
                let alpha_i: Vec<f64> = (0..npts).map(|i| e.kcoef[i * e.nk]).collect();
                let tau0 = calc_opt_depth(&ray.lambda, &alpha_i);
                let tau: Vec<f64> = tau0.iter().map(|v| -v).collect();
                // GRTRANS sets nequations from the camera's nvals. Polarized
                // coefficients can also drive an intensity-only calculation.
                if r.neq == 4 && e.neq == 4 {
                    let jv: Vec<[f64; 4]> = (0..npts)
                        .map(|i| [e.j[i * 4], e.j[i * 4 + 1], e.j[i * 4 + 2], e.j[i * 4 + 3]])
                        .collect();
                    let kv: Vec<[f64; 7]> = (0..npts)
                        .map(|i| {
                            let b = i * e.nk;
                            [
                                e.kcoef[b],
                                e.kcoef[b + 1],
                                e.kcoef[b + 2],
                                e.kcoef[b + 3],
                                e.kcoef[b + 4],
                                e.kcoef[b + 5],
                                e.kcoef[b + 6],
                            ]
                        })
                        .collect();
                    let (intensity, nptsout) = integrate(
                        r.method,
                        &ray.lambda,
                        &jv,
                        &kv,
                        &tau,
                        opts.thin,
                        opts.hmax,
                        opts.oatol,
                        opts.ortol,
                    );
                    r.npts = nptsout;
                    // upstream copies only r%neq (= nvals) rows of the
                    // integrated Stokes vector
                    for i in 0..npts {
                        for q in 0..nvals.min(4) {
                            r.i[q * npts + i] = intensity[i][q] * fac * lbh;
                        }
                    }
                } else {
                    let j1: Vec<f64> = (0..npts).map(|i| e.j[i * e.neq]).collect();
                    let k1: Vec<f64> = (0..npts).map(|i| e.kcoef[i * e.nk]).collect();
                    // upstream: lsoda solves the scalar ODE over the trimmed
                    // window; delo/formal use the trapezoidal quadrature
                    let (intensity, nptsout) = grtrans_transfer::integrate_scalar(
                        r.method,
                        &ray.lambda,
                        &j1,
                        &k1,
                        &tau,
                        opts.hmax,
                        opts.oatol,
                        opts.ortol,
                    );
                    r.npts = nptsout;
                    for i in 0..npts {
                        r.i[i] = intensity[i] * fac * lbh;
                    }
                }
                if nextra == 19 {
                    let values = crate::diagnostics::integrated(ray, &f, &e, &r, &tau);
                    r.diagnostics.copy_from_slice(&values);
                }
                if debug.is_some() && k + 1 == nfreq {
                    debug_tau = Some(tau);
                }
            } else {
                invariant_emis(&mut e, &rshift, 3);
                // Save the image intensity before transpol updates the debug emissivity.
                r.copy_surface_intensity(&e);
                if nextra >= 7 {
                    let (s2psi, c2psi, emission_cosine) =
                        transpol(ray, 0, rshift[0], &mut e.j[..e.neq], atmosphere);
                    r.diagnostics.copy_from_slice(&[
                        s2xi[0],
                        s2psi,
                        emission_cosine,
                        ang[0],
                        cosne[0],
                        c2xi[0],
                        c2psi,
                    ]);
                }
            }
            let count = nextra.min(r.diagnostics.len());
            let start = k * channels + nvals;
            out[start..start + count].copy_from_slice(&r.diagnostics[..count]);
            for q in 0..nvals.min(e.neq) {
                out[k * channels + q] = r.i[q * npts + r.npts - 1];
            }
        } else if debug.is_some() && k + 1 == nfreq {
            r.i.fill(0.0);
        }
        if k + 1 == nfreq {
            if let (Some(text), Some(basis)) = (debug.take(), basis.as_deref()) {
                crate::geodebug::geometry(text, ray, sp, fac);
                crate::geodebug::transfer(
                    text,
                    ray,
                    &f,
                    &e,
                    &r,
                    basis,
                    &s2xi,
                    &c2xi,
                    debug_tau.as_deref(),
                    fac,
                    lbh,
                );
            }
        }
    }
    out
}
