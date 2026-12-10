//! Image orchestration: camera setup, parallel pixel loop, binary output.
//!
//! Mirrors the inclination, time, accretion-rate and frequency loops in upstream GRTRANS.

use crate::driver::{trace_ray_with_diagnostics, TraceOptions};
use crate::inputs::{freqs, mdots, mus, Inputs};
use grtrans_geodesics::rays::{initialize_geodesic, initialize_pixels, GeokerrArgs};
use grtrans_physics::fluid::{
    try_load_fluid_model, FluidArgs, ModelState, SourceParams, CONSTANT_SOURCE, TAIL_SOURCE,
};
use rayon::prelude::*;
use std::io::Write;
use std::path::Path;

/// Load the fluid model and snapshot window specified by a main input deck.
pub fn load_input_fluid(inp: &Inputs) -> Result<grtrans_physics::fluid::LoadedFluid, String> {
    let fargs = FluidArgs {
        dfile: inp.fdfile.clone(),
        hfile: inp.fhfile.clone(),
        gfile: inp.fgfile.clone(),
        sim: inp.fsim.clone(),
        nt: inp.fnt as i32,
        indf: inp.findf as i32,
        nfiles: inp.fnfiles as i32,
        jonfix: inp.fjonfix as i32,
        offset: inp.foffset as i32,
        dindf: inp.fdindf as i32,
        magcrit: inp.fmagcrit as i32,
        scalefac: inp.fscalefac,
        mdot: inp.fmdot,
        mbh: inp.mbh,
        rin: inp.frin,
        rout: inp.frout,
        sigcut: inp.sigcut,
        tscl: inp.ftscl,
        rscl: inp.frscl,
        nw: inp.fnw as i32,
        nfreq_tab: inp.fnfreq_tab as i32,
        nr: inp.fnr as i32,
        wmin: inp.fwmin,
        wmax: inp.fwmax,
        fmin: inp.ffmin,
        fmax: inp.ffmax,
        rmax: inp.frmax,
        sigt: inp.fsigt,
        fcol: inp.ffcol,
        rspot: inp.frspot,
        r0spot: inp.fr0spot,
        n0spot: inp.fn0spot,
        nscl: inp.fnscl,
        nnthscl: inp.fnnthscl,
        nnthp: inp.fnnthp,
        beta: inp.fbeta,
        bl06: inp.fbl06 as i32,
        np: inp.fnp,
        tp: inp.ftp,
        thin: inp.fthin,
        thout: inp.fthout,
        phiin: inp.fphiin,
        phiout: inp.fphiout,
        ..Default::default()
    };
    if inp.fname == "HARM" && inp.nt > 1 {
        grtrans_physics::fluid::load_harm_series_for_camera(&fargs, Some(inp.spin))
    } else if inp.fname == "HARM3D" && inp.nt > 1 {
        grtrans_physics::fluid::load_harm3d_series(&fargs, inp.spin)
    } else {
        try_load_fluid_model(&inp.fname, inp.spin, &fargs)
    }
}

/// One camera image (all pixels for one mu/mdot/frequency combination).
#[derive(Clone, Debug, Default)]
pub struct Image {
    pub nx: usize,
    pub ny: usize,
    /// Output channels per pixel, including requested diagnostics.
    pub nvals: usize,
    pub nu: f64,
    /// pixel locations (alpha, beta), one per pixel
    pub ab: Vec<[f32; 2]>,
    /// Row-major [pixel][channel], with diagnostics following the Stokes values.
    pub ivals: Vec<f32>,
}

/// Run the full pipeline described by `inputs`.
pub fn run(inp: &Inputs) -> Vec<Image> {
    try_run(inp).unwrap_or_else(|err| panic!("{err}"))
}

/// Run an image calculation, returning an input error for invalid camera bounds or an unsupported fluid model.
pub fn try_run(inp: &Inputs) -> Result<Vec<Image>, String> {
    if !inp.use_geokerr {
        return Err("use_geokerr must be true: c76cb11 has no alternate ray solver".into());
    }
    if !matches!(inp.standard, 1 | 2) {
        return Err(
            "camera standard must be 1 or 2; use the CLI for interactive standard=99".into(),
        );
    }
    let source_type = match inp.stype.trim() {
        "const" => CONSTANT_SOURCE,
        "tail" => TAIL_SOURCE,
        name => return Err(format!("unsupported source type stype={name:?}")),
    };
    if inp.coefindx.iter().any(|&flag| flag != 0 && flag != 1) {
        return Err("coefindx entries must be 0 or 1".into());
    }
    if inp.nt < 1 {
        return Err("nt must be positive".into());
    }
    if matches!(inp.ename.as_str(), "BINS" | "HYBRIDTHBINS")
        && (inp.fname != "KORALNTH" || inp.nvals != 1)
    {
        return Err("binned emissivity requires fname=KORALNTH and nvals=1".into());
    }
    if matches!(inp.fname.as_str(), "KORAL" | "KORALNTH")
        && (!(inp.gmin < 0.0) || !inp.ftscl.is_finite() || inp.ftscl < 0.0)
    {
        return Err("2D KORAL requires gmin < 0 for its stored electron temperature and finite, nonnegative ftscl".into());
    }
    let volume = matches!(
        inp.fname.as_str(),
        "KORAL3D" | "KORAL3D_DISK" | "KORAL3D_TOPJET" | "KORAL3D_BOTJET"
    );
    if volume
        && (!(inp.gmin < 0.0 || inp.gmin >= 1.0)
            || !inp.gmin.is_finite()
            || !inp.ftscl.is_finite()
            || inp.ftscl < 0.0)
    {
        return Err("KORAL3D requires gmin < 0 or gmin >= 1 and finite nonnegative ftscl".into());
    }
    if (volume
        || matches!(
            inp.fname.as_str(),
            "HARM" | "HARM3D" | "IHARM" | "MB09" | "THICKDISK" | "HARMPI" | "KORAL" | "KORALNTH"
        ))
        && (i32::try_from(inp.findf).is_err() || i32::try_from(inp.fnt).is_err())
    {
        return Err(format!(
            "{} findf and fnt exceed the supported integer range",
            inp.fname
        ));
    }
    let [nx, ny, steps] = inp.nn;
    let dimension = |value| {
        usize::try_from(value)
            .ok()
            .filter(|&n| n > 0)
            .ok_or_else(|| {
                format!(
                    "nn must contain three positive dimensions, got {:?}",
                    inp.nn
                )
            })
    };
    let (nro, nphi, nup) = (dimension(nx)?, dimension(ny)?, dimension(steps)?);
    let pixel_count = nx.checked_mul(ny).ok_or("camera pixel count overflows")?;
    let npix = usize::try_from(pixel_count).map_err(|_| "camera pixel count overflows")?;
    let nvals = inp.nvals as usize;
    let nextra = crate::diagnostics::count(inp.extra == 1, nup);
    let channels = nvals + nextra;

    // Decks use inclusive, one-based bounds; negative values select the default endpoint.
    let first = if inp.i1 < 0 { 1 } else { inp.i1 };
    let last = if inp.i2 < 0 {
        pixel_count
    } else {
        inp.i2.min(pixel_count)
    };
    if first < 1 || first > last {
        return Err(format!(
            "invalid pixel range i1={}, i2={} for {pixel_count} camera pixels",
            inp.i1, inp.i2
        ));
    }
    let pixels = (first - 1) as usize..last as usize;

    let mut loaded = load_input_fluid(inp)?;

    if matches!(loaded.state, ModelState::None) {
        return Err(format!("unsupported fluid model fname={:?}", inp.fname));
    }

    if let ModelState::Harmpi(series) = &loaded.state {
        if inp.gmin < 0. && !series.electrons() {
            return Err("HARMPI negative gmin requires electron entropy columns".into());
        }
    }
    if let ModelState::Iharm(series) = &loaded.state {
        if inp.gmin == -1.0 && !series.electrons() {
            return Err("IHARM gmin=-1 requires the electron entropy column".into());
        }
    }
    let freq_grid = freqs(inp);
    let mdot_grid = mdots(inp);
    let mu_grid = mus(inp);
    // upstream read_inputs: epotherargs = [delta, weights...] (one weight
    // when nweights==1, else the six defaults).
    let otherargs = inp.epotherargs.clone().unwrap_or_else(|| {
        let mut args = vec![inp.delta];
        if inp.nweights == 1 {
            args.push(1.0);
        } else {
            args.extend_from_slice(&[
                0.10714295, 0.4459917, 1.34219997, 2.17450422, 1.36515333, 0.52892829,
            ]);
        }
        args
    });
    let min_args = match inp.ename.as_str() {
        "MAXJUTT" => 2,
        "MAXCOMP" => 3,
        _ => 0,
    };
    if otherargs.len() < min_args {
        return Err(format!(
            "{} requires at least {min_args} epotherargs values",
            inp.ename
        ));
    }
    let atmosphere = if inp.ename.trim_end() == "BBPOL" {
        match grtrans_core::chandra::ChandraTableF32::read(Path::new("ch24_vals.txt")) {
            Ok(table) => Some(table),
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => None,
            Err(err) => return Err(format!("ch24_vals.txt: {err}")),
        }
    } else {
        None
    };
    let opts = TraceOptions {
        ename: inp.ename.clone(),
        coefindx: inp.coefindx.map(|flag| flag == 1),
        iname: inp.iname.clone(),
        nvals,
        freqs: freq_grid.clone(),
        otherargs,
        ..Default::default()
    };

    let mut images = Vec::new();
    for (mu_index, &mu0) in mu_grid.iter().enumerate() {
        let mut args: GeokerrArgs = initialize_pixels(
            inp.use_geokerr,
            inp.standard,
            mu0,
            inp.phi0,
            inp.spin,
            inp.uout,
            inp.uin,
            inp.rcut,
            inp.nrotype,
            inp.gridvals[0],
            inp.gridvals[1],
            inp.gridvals[2],
            inp.gridvals[3],
            nro,
            nphi,
            nup,
        );
        if inp.nload > 1 {
            // initialize_geo_tabs disables extra turning-point samples for the
            // timing pass and leaves them disabled for the subsequent trace.
            args.nup = 1;
            args.kext = 0;
            args.next = 0;
            args.mufill = 0;
            let arrival_times: Vec<f64> = pixels
                .clone()
                .into_par_iter()
                .map(|pixel| {
                    let (ray, _) = initialize_geodesic(&args, pixel);
                    ray.initial_time(false)
                })
                .collect();
            args.t0[pixels.clone()].copy_from_slice(&arrival_times);
            let latest = args.t0.iter().copied().fold(0.0, f64::max);
            for t in &mut args.t0 {
                *t = if *t > 0.0 { *t - latest } else { 0.0 };
            }
            let earliest = args.t0.iter().copied().fold(0.0, f64::min);
            for t in &mut args.t0 {
                *t -= earliest;
            }
            args.nup = nup;
        }
        for frame in 0..inp.nt {
            for (mdot_index, &mdot) in mdot_grid.iter().enumerate() {
                let sp = SourceParams {
                    nfac: inp.ftscl,
                    bfac: inp.frscl,
                    mbh: inp.mbh,
                    mdot,
                    p1: inp.p1,
                    p2: inp.p2,
                    gmax: inp.gmax,
                    gminval: inp.gmin,
                    jetalphaval: inp.jetalpha,
                    muval: inp.muval,
                    sigcut: inp.sigcut,
                    gmin: vec![inp.gmin; nup],
                    mu: vec![inp.muval; nup],
                    jetalpha: vec![inp.jetalpha; nup],
                    type_: source_type,
                };
                // parallel over pixels (each ray is independent; results are
                // deterministic and order-preserving)
                // A single formatted geodebug.out can describe only one ray.
                // Match a serial traversal's final pixel, camera and frequency.
                let save_debug = inp.debug == 1
                    && mu_index + 1 == mu_grid.len()
                    && frame + 1 == inp.nt
                    && mdot_index + 1 == mdot_grid.len();
                let parallel_end = pixels.end - usize::from(save_debug);
                let trace = |i, debug: Option<&mut String>| {
                    let (ray, status) = initialize_geodesic(&args, i);
                    let mut local = loaded.clone();
                    let values = trace_ray_with_diagnostics(
                        &mut local,
                        &ray,
                        status,
                        &sp,
                        &opts,
                        nextra,
                        debug,
                        atmosphere.as_ref(),
                    );
                    (i, values)
                };
                let mut results: Vec<_> = (pixels.start..parallel_end)
                    .into_par_iter()
                    .map(|i| trace(i, None))
                    .collect();
                if save_debug {
                    let mut text = String::new();
                    results.push(trace(parallel_end, Some(&mut text)));
                    crate::geodebug::save(&text).map_err(|e| format!("geodebug.out: {e}"))?;
                }

                for k in 0..freq_grid.len() {
                    let mut img = Image {
                        nx: nro,
                        ny: nphi,
                        nvals: channels,
                        nu: freq_grid[k],
                        ab: vec![[0.0; 2]; npix],
                        ivals: vec![0.0f32; npix * channels],
                    };
                    for (i, p) in args.pixels.iter().enumerate() {
                        img.ab[i] = [p.alpha as f32, p.beta as f32];
                    }
                    for (i, vals) in &results {
                        for q in 0..channels {
                            img.ivals[i * channels + q] = vals[k * channels + q] as f32;
                        }
                    }
                    images.push(img);
                }
            }
            if frame + 1 < inp.nt {
                // Both Fortran hotspot routines take dt in single precision.
                let dt = inp.dt as f32;
                match &mut loaded.state {
                    ModelState::Harmpi(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?
                    }
                    ModelState::Thickdisk(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?
                    }
                    ModelState::Mb09(window) => std::sync::Arc::make_mut(window).advance(inp.dt)?,
                    ModelState::Iharm(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?;
                    }
                    ModelState::Koral(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?
                    }
                    ModelState::HarmSeries(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?
                    }
                    ModelState::Harm3dSeries(window) => {
                        std::sync::Arc::make_mut(window).advance(inp.dt)?
                    }
                    ModelState::Hotspot(spot) => spot.advance(dt),
                    ModelState::Schnittman(spot) => spot.tspot = f64::from(spot.tspot as f32 + dt),
                    _ => {}
                }
            }
        }
    }
    Ok(images)
}

/// Write one image in the upstream plain-binary format
/// (`kwrite_raytrace_camera`, cflag=0): Fortran unformatted records
/// `nx,ny,nvals`; `nkey`; one record per key; `ab`; `ivals`.
pub fn write_binary(images: &[Image], path: &Path) -> std::io::Result<()> {
    let mut f = std::fs::File::create(path)?;
    for img in images {
        let mut w = |bytes: &[u8]| -> std::io::Result<()> {
            f.write_all(&(bytes.len() as i32).to_le_bytes())?;
            f.write_all(bytes)?;
            f.write_all(&(bytes.len() as i32).to_le_bytes())?;
            Ok(())
        };
        let mut rec = Vec::new();
        for v in [img.nx as i32, img.ny as i32, img.nvals as i32] {
            rec.extend_from_slice(&v.to_le_bytes());
        }
        w(&rec)?;
        // pgrtrans passes NX, NY and the per-camera frequency as default REAL.
        w(&3i32.to_le_bytes())?;
        for value in [img.nx as f32, img.ny as f32, img.nu as f32] {
            w(&value.to_le_bytes())?;
        }
        let mut ab = Vec::with_capacity(img.ab.len() * 8);
        for p in &img.ab {
            ab.extend_from_slice(&p[0].to_le_bytes());
            ab.extend_from_slice(&p[1].to_le_bytes());
        }
        w(&ab)?;
        let mut iv = Vec::with_capacity(img.ivals.len() * 4);
        for v in &img.ivals {
            iv.extend_from_slice(&v.to_le_bytes());
        }
        w(&iv)?;
    }
    Ok(())
}
