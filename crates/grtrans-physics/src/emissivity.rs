//! Emissivity dispatch and blackbody models.
//!
//! Direct translation of `emis.f90` (upstream GRTRANS): emissivity types,
//! the `emis` object, the K-buffer (11-output) convention, blackbody
//! models (BB/FBB/BBPOL), and the frame rotations/scalings applied by the
//! driver.

use crate::maxwell::{calc_maxcomp, calc_maxjutt};
use crate::polsynch::{
    brememis_heroic, planck_at, polsynchpl, polsynchth, sympolemisth, synchemis, synchpl,
};
use grtrans_core::chandra::{interp_chandra_tab24_f32, ChandraTableF32};

/// Upstream emissivity type constants (`emis.f90` lines 10-17).
pub mod etype {
    pub const ELAMBDA: i32 = 0;
    pub const ESYNCHTH: i32 = 1;
    pub const EPOLSYNCHTH: i32 = 2;
    pub const ESYNCHPL: i32 = 3;
    pub const EPOLSYNCHPL: i32 = 4;
    pub const EBREMS: i32 = 5;
    pub const ELINE: i32 = 6;
    pub const EIRON: i32 = 7;
    pub const EBB: i32 = 8;
    pub const EBBPOL: i32 = 9;
    pub const EINTERP: i32 = 10;
    pub const EFBB: i32 = 11;
    pub const ERHO: i32 = 12;
    pub const ESYNCHTHAV: i32 = 13;
    pub const ESYNCHTHAVNOABS: i32 = 14;
    pub const EPOLSYNCHSYMTH: i32 = 15;
    pub const EHYBRIDTHPL: i32 = 20;
    pub const EHYBRIDTH: i32 = 21;
    pub const EHYBRIDPL: i32 = 22;
    pub const EMAXJUTT: i32 = 23;
    pub const EMAXCOMP: i32 = 24;
    pub const EBINS: i32 = 25;
    pub const EHYBRIDTHBINS: i32 = 26;
    pub const ESYNCHTHBREMS: i32 = 27;
}

/// Upstream `emis_params`.
#[derive(Clone, Debug, Default)]
pub struct EmisParams {
    pub gmin: Vec<f64>,
    pub mu: Vec<f64>,
    pub nfreq_tab: i32,
    pub freq_tab: Vec<f64>,
    /// Transfer columns to update for polarized models (all seven by default).
    pub coefficient_mask: Option<[bool; 7]>,
    /// Per-call MAXJUTT or MAXCOMP decomposition. Defaults to the model's arguments.
    pub otherargs: Option<Vec<f64>>,
}

impl EmisParams {
    /// Start a ray with space for its cutoffs and temperature ratios. The
    /// seven flags select polarized opacity and Faraday columns in native order.
    pub fn initialize(&mut self, points: usize, coefficient_mask: [bool; 7]) {
        self.gmin = vec![0.0; points];
        self.mu = vec![0.0; points];
        self.coefficient_mask = Some(coefficient_mask);
    }

    /// Release per-ray storage. Frequency tables and decomposition arguments
    /// belong to the caller and can be reused for the next ray.
    pub fn release(&mut self) {
        self.gmin = Vec::new();
        self.mu = Vec::new();
        self.coefficient_mask = Some([false; 7]);
    }
}

/// Plasma arrays supplied to the Fortran emissivity assignment routine.
/// Spectral flux and electron density tables are point-major, with frequency
/// or electron bin varying fastest. The selected model takes ownership of its table.
#[derive(Default)]
pub struct PlasmaInputs<'a> {
    pub density: &'a [f64],
    pub nonthermal_density: &'a [f64],
    pub field: &'a [f64],
    pub temperature: &'a [f64],
    pub bin_density: Vec<f64>,
    pub spectral_flux: Vec<f64>,
    pub frequencies: Vec<f64>,
}

/// Upstream `emis`.
#[derive(Clone, Debug)]
pub struct Emis {
    pub type_: i32,
    pub neq: usize,
    pub nk: usize,
    pub npts: usize,
    /// Frequency count supplied when preparing the ray.
    pub nfreq: usize,
    /// emission coefficients (npts x neq): jI, jQ, jU, jV
    pub j: Vec<f64>,
    /// transfer coefficients (npts x nk): alphaI,Q,U,V and Faraday terms
    pub kcoef: Vec<f64>,
    pub rshift: Vec<f64>,
    pub incang: Vec<f64>,
    pub cosne: Vec<f64>,
    pub gmin: Vec<f64>,
    pub tcgs: Vec<f64>,
    pub ncgs: Vec<f64>,
    pub ncgsnth: Vec<f64>,
    pub bcgs: Vec<f64>,
    pub fcol: f64,
    pub p: Vec<f64>,
    pub gmax: f64,
    /// upstream `ep%otherargs` (MAXJUTT/MAXCOMP decomposition arguments)
    pub otherargs: Vec<f64>,
    /// per-point flux table for INTERP (point-major, freq-fastest)
    pub fnu: Vec<f64>,
    /// frequency grid for INTERP
    pub freqarr: Vec<f64>,
    pub electron_bins: Option<crate::binned::GammaBins>,
    pub bin_density: Vec<f64>,
}

impl Emis {
    /// Upstream `select_emissivity_values`.
    pub fn select(ename: &str) -> Emis {
        let mut e = Emis {
            type_: -1,
            neq: 0,
            nk: 0,
            npts: 0,
            nfreq: 0,
            j: Vec::new(),
            kcoef: Vec::new(),
            rshift: Vec::new(),
            incang: Vec::new(),
            cosne: Vec::new(),
            gmin: Vec::new(),
            tcgs: Vec::new(),
            ncgs: Vec::new(),
            ncgsnth: Vec::new(),
            bcgs: Vec::new(),
            fcol: 1.8,
            p: Vec::new(),
            gmax: 1e5,
            otherargs: Vec::new(),
            fnu: Vec::new(),
            freqarr: Vec::new(),
            electron_bins: None,
            bin_density: Vec::new(),
        };
        e.type_ = match ename {
            "POLSYNCHSYMTH" => etype::EPOLSYNCHSYMTH,
            "POLSYNCHTH" => etype::EPOLSYNCHTH,
            "SYNCHTHAV" => etype::ESYNCHTHAV,
            "POLSYNCHPL" => etype::EPOLSYNCHPL,
            "SYNCHPL" => etype::ESYNCHPL,
            "HYBRIDTH" => etype::EHYBRIDTH,
            "HYBRIDPL" => etype::EHYBRIDPL,
            "HYBRIDTHPL" => etype::EHYBRIDTHPL,
            "BINS" => etype::EBINS,
            "HYBRIDTHBINS" => etype::EHYBRIDTHBINS,
            "BREMS" => etype::EBREMS,
            "SYNCHTHBREMS" => etype::ESYNCHTHBREMS,
            "SYNCHTHAVNOABS" => etype::ESYNCHTHAVNOABS,
            "MAXJUTT" => etype::EMAXJUTT,
            "MAXCOMP" => etype::EMAXCOMP,
            "lambda" => etype::ELAMBDA,
            "BB" => etype::EBB,
            "FBB" => etype::EFBB,
            "RHO" => etype::ERHO,
            "BBPOL" => etype::EBBPOL,
            "INTERP" => etype::EINTERP,
            "INTERPPOL" => etype::EINTERP,
            _ => {
                eprintln!("WARNING -- Emissivity not recognized: {ename}");
                -1
            }
        };
        e.neq = match e.type_ {
            etype::EINTERP if ename == "INTERPPOL" => 4,
            etype::EPOLSYNCHTH
            | etype::EPOLSYNCHSYMTH
            | etype::EPOLSYNCHPL
            | etype::EBBPOL
            | etype::EHYBRIDTH
            | etype::EHYBRIDPL
            | etype::EHYBRIDTHPL
            | etype::EMAXJUTT
            | etype::EMAXCOMP => 4,
            _ => 1,
        };
        e.nk = 1 + e.neq * (e.neq - 1) / 2;
        e
    }

    /// Initialize a ray without supplying table dimensions. This convenience
    /// form also provides zeroed thermal buffers for manually populated models.
    pub fn initialize(&mut self, npts: usize, rshift: &[f64], ang: &[f64], cosne: &[f64]) {
        self.initialize_frame(npts, rshift, ang, cosne);
        if matches!(self.type_, etype::EPOLSYNCHSYMTH | etype::EBINS) {
            self.ncgs = vec![0.0; npts];
            self.tcgs = vec![0.0; npts];
            if self.type_ == etype::EPOLSYNCHSYMTH {
                self.bcgs = vec![0.0; npts];
            }
        }
    }

    /// Initialize the arrays for the selected model with explicit table dimensions.
    /// Frequency is the fastest axis of a spectrum and bin is the fastest axis
    /// of an electron density table. Supply a Lorentz-factor grid for binned models.
    pub fn initialize_with_tables(
        &mut self,
        rshift: &[f64],
        ang: &[f64],
        cosne: &[f64],
        nfreq: usize,
        electron_grid: Option<crate::binned::GammaBins>,
    ) -> Result<(), &'static str> {
        let points = rshift.len();
        if ang.len() != points || cosne.len() != points {
            return Err("redshifts, angles and emission cosines must have the same length");
        }
        let binned = matches!(self.type_, etype::EBINS | etype::EHYBRIDTHBINS);
        let columns = if binned {
            electron_grid
                .as_ref()
                .map(|grid| grid.len())
                .filter(|&n| n > 0)
                .ok_or("binned emission requires a nonempty electron grid")?
        } else if self.type_ == etype::EINTERP {
            nfreq
        } else {
            0
        };
        let size = points
            .checked_mul(columns)
            .ok_or("emission table size overflow")?;
        self.initialize_frame(points, rshift, ang, cosne);
        self.nfreq = nfreq;
        if binned {
            self.electron_bins = electron_grid;
            self.bin_density = vec![0.0; size];
        } else if self.type_ == etype::EINTERP {
            self.fnu = vec![0.0; size];
            self.freqarr = vec![0.0; nfreq];
        }
        Ok(())
    }

    fn initialize_frame(&mut self, npts: usize, rshift: &[f64], ang: &[f64], cosne: &[f64]) {
        self.npts = npts;
        self.nfreq = 0;
        self.j = vec![0.0; npts * self.neq];
        self.kcoef = vec![0.0; npts * self.nk];
        self.rshift = rshift.to_vec();
        self.incang = ang.to_vec();
        self.cosne = cosne.to_vec();
        self.gmin = vec![0.0; npts];
        if self.type_ == etype::EBBPOL {
            self.incang.fill(0.0);
        }
        self.reset_plasma_arrays(npts);
    }

    fn reset_plasma_arrays(&mut self, points: usize) {
        match self.type_ {
            etype::EBBPOL | etype::EBB | etype::EFBB => self.tcgs = vec![0.0; points],
            etype::EBINS => self.bcgs = vec![0.0; points],
            etype::ERHO => self.ncgs = vec![0.0; points],
            etype::EBREMS => {
                self.ncgs = vec![0.0; points];
                self.tcgs = vec![0.0; points];
            }
            etype::EHYBRIDTHBINS
            | etype::EPOLSYNCHTH
            | etype::ESYNCHTHAV
            | etype::ESYNCHTHBREMS
            | etype::ESYNCHTHAVNOABS
            | etype::EMAXJUTT
            | etype::EMAXCOMP => {
                self.ncgs = vec![0.0; points];
                self.tcgs = vec![0.0; points];
                self.bcgs = vec![0.0; points];
            }
            etype::EPOLSYNCHPL
            | etype::ESYNCHPL
            | etype::EHYBRIDTHPL
            | etype::EHYBRIDTH
            | etype::EHYBRIDPL => {
                self.ncgs = vec![0.0; points];
                self.tcgs = vec![0.0; points];
                self.bcgs = vec![0.0; points];
                self.ncgsnth = vec![0.0; points];
                self.p = vec![0.0; points];
            }
            _ => {}
        }
    }

    /// Release the arrays freed by Fortran's `del_emissivity`. The tabulated
    /// frequency grid, the binned Lorentz factors, and selected angle or density
    /// arrays survive where the original module retains them.
    pub fn release(&mut self) {
        self.npts = 0;
        self.j = Vec::new();
        self.kcoef = Vec::new();
        self.rshift = Vec::new();
        self.gmin = Vec::new();
        self.cosne = Vec::new();
        self.reset_plasma_arrays(0);
        match self.type_ {
            etype::ELAMBDA | etype::EBREMS => {}
            etype::EINTERP => self.fnu = Vec::new(),
            etype::EBINS | etype::EHYBRIDTHBINS => {
                self.incang = Vec::new();
                self.bin_density = Vec::new();
            }
            etype::EPOLSYNCHSYMTH => {
                self.incang = Vec::new();
                self.ncgs = Vec::new();
                self.bcgs = Vec::new();
                self.tcgs = Vec::new();
            }
            _ => self.incang = Vec::new(),
        }
    }

    /// Assign the arrays selected by the active emissivity model in `emis.f90`.
    pub fn assign_plasma(&mut self, inputs: PlasmaInputs<'_>) {
        self.assign_params(inputs.temperature);
        self.assign_synch_params(
            inputs.density,
            inputs.nonthermal_density,
            inputs.field,
            inputs.temperature,
        );
        match self.type_ {
            etype::EBINS | etype::EHYBRIDTHBINS => self.bin_density = inputs.bin_density,
            etype::EINTERP => {
                self.fnu = inputs.spectral_flux;
                self.freqarr = inputs.frequencies;
            }
            _ => {}
        }
    }

    /// Apply the assignment from the historical `emis_old.f90` module.
    pub fn assign_historical_plasma(&mut self, inputs: PlasmaInputs<'_>) {
        match self.type_ {
            etype::EPOLSYNCHTH | etype::ESYNCHTHAV | etype::ESYNCHTHAVNOABS => {
                self.ncgsnth = inputs.nonthermal_density.to_vec();
            }
            etype::EPOLSYNCHPL
            | etype::ESYNCHPL
            | etype::EBB
            | etype::EFBB
            | etype::EBBPOL
            | etype::ERHO
            | etype::EINTERP => {}
            _ => return,
        }
        self.assign_plasma(inputs);
    }

    /// Upstream `assign_emis_params` for the synchrotron types.
    pub fn assign_synch_params(
        &mut self,
        ncgs: &[f64],
        ncgsnth: &[f64],
        bcgs: &[f64],
        tcgs: &[f64],
    ) {
        match self.type_ {
            etype::EPOLSYNCHPL | etype::ESYNCHPL => {
                self.ncgs = ncgs.to_vec();
                self.ncgsnth = ncgsnth.to_vec();
                self.bcgs = bcgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            etype::EBINS => self.bcgs = bcgs.to_vec(),
            etype::EHYBRIDTHBINS
            | etype::EPOLSYNCHTH
            | etype::EPOLSYNCHSYMTH
            | etype::ESYNCHTHAV => {
                self.ncgs = ncgs.to_vec();
                self.bcgs = bcgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            etype::ESYNCHTHBREMS | etype::ESYNCHTHAVNOABS => {
                self.ncgs = ncgs.to_vec();
                self.bcgs = bcgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            etype::ERHO => self.ncgs = ncgs.to_vec(),
            etype::EBREMS => {
                self.ncgs = ncgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            etype::EMAXJUTT | etype::EMAXCOMP => {
                self.ncgs = ncgs.to_vec();
                self.bcgs = bcgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            etype::EHYBRIDTHPL | etype::EHYBRIDTH | etype::EHYBRIDPL => {
                self.ncgs = ncgs.to_vec();
                self.ncgsnth = ncgsnth.to_vec();
                self.bcgs = bcgs.to_vec();
                self.tcgs = tcgs.to_vec();
            }
            _ => {}
        }
    }

    /// Configure the active electron distribution. Binned models take a new grid
    /// or reuse the one installed by fluid conversion. Temperatures are already
    /// in electron units when the active Fortran dispatcher receives them.
    pub fn configure_model(
        &mut self,
        power_law_index: f64,
        minimum_lorentz_factors: &[f64],
        maximum_lorentz_factor: f64,
        electron_grid: Option<crate::binned::GammaBins>,
    ) -> Result<(), &'static str> {
        match self.type_ {
            etype::ESYNCHPL
            | etype::EPOLSYNCHPL
            | etype::EHYBRIDTHPL
            | etype::EHYBRIDTH
            | etype::EHYBRIDPL => {
                self.set_synchpl_model(
                    power_law_index,
                    minimum_lorentz_factors,
                    maximum_lorentz_factor,
                );
            }
            etype::EBINS | etype::EHYBRIDTHBINS => {
                if electron_grid
                    .as_ref()
                    .or(self.electron_bins.as_ref())
                    .is_none_or(|g| g.len() == 0)
                {
                    return Err("binned emission requires a nonempty electron Lorentz-factor grid");
                }
                if let Some(grid) = electron_grid {
                    self.electron_bins = Some(grid);
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// Configure a distribution as in the historical Fortran dispatcher.
    /// Its polarized thermal branch applies the supplied temperature ratios on each call.
    pub fn configure_historical_model(
        &mut self,
        power_law_index: f64,
        minimum_lorentz_factors: &[f64],
        maximum_lorentz_factor: f64,
        temperature_ratios: &[f32],
    ) {
        match self.type_ {
            etype::EPOLSYNCHTH => self.apply_historical_temperature_ratio(temperature_ratios),
            etype::EPOLSYNCHPL | etype::ESYNCHPL => {
                self.set_synchpl_model(
                    power_law_index,
                    minimum_lorentz_factors,
                    maximum_lorentz_factor,
                );
            }
            _ => {}
        }
    }

    /// Historical `emis_old.f90` temperature prescription, applied after assigning
    /// plasma inputs and before evaluating polarized thermal coefficients.
    /// The active camera computes electron temperatures during fluid conversion.
    pub fn apply_historical_temperature_ratio(&mut self, mu: &[f32]) {
        assert_eq!(mu.len(), self.tcgs.len());
        for (temperature, &ratio) in self.tcgs.iter_mut().zip(mu) {
            *temperature *= f64::from(ratio);
        }
    }

    /// Upstream `emis_model_synchpl`: store p, gmin, gmax for the power-law
    /// model.
    pub fn set_synchpl_model(&mut self, p: f64, gmin: &[f64], gmax: f64) {
        // The driver copies source values into the default REAL fields of
        // emis_params before the model stores them in double precision.
        self.p = vec![f64::from(p as f32); self.npts];
        self.gmin = gmin.iter().map(|&value| f64::from(value as f32)).collect();
        self.gmax = f64::from(gmax as f32);
    }

    /// Upstream `assign_emis_params` for the ported types.
    pub fn assign_params(&mut self, tcgs: &[f64]) {
        match self.type_ {
            etype::EBB | etype::EFBB | etype::EBBPOL => {
                self.tcgs = tcgs.to_vec();
            }
            _ => {}
        }
    }

    /// Upstream `calc_emissivity` for the ported types. `nu` is the emitted
    /// frequency at each point (observed frequency divided by the redshift).
    pub fn calc_emissivity(&mut self, nu: &[f64]) {
        self.calc_emissivity_selected(nu, &[true; 7]);
    }

    /// Upstream coefindx order: alpha I/Q/U/V, then rho Q/U/V.
    pub fn calc_emissivity_selected(&mut self, nu: &[f64], selected: &[bool; 7]) {
        self.calc_emissivity_with_table(nu, selected, None)
    }

    /// Calculate coefficients with a caller-supplied BBPOL atmosphere table.
    pub fn calc_emissivity_with_table(
        &mut self,
        nu: &[f64],
        selected: &[bool; 7],
        atmosphere: Option<&ChandraTableF32>,
    ) {
        self.calc_coefficients(nu, selected, atmosphere, None);
    }

    fn calc_coefficients(
        &mut self,
        nu: &[f64],
        selected: &[bool; 7],
        atmosphere: Option<&ChandraTableF32>,
        otherargs: Option<&[f64]>,
    ) {
        if self.type_ == etype::ELAMBDA {
            lambda(self);
            return;
        }
        let npts = self.npts;
        // K buffer with the upstream 11-column convention:
        // [jI, jQ, jU, jV, alphaI, alphaQ, alphaU, alphaV, rhoQ, rhoU, rhoV]
        let mut kb = vec![0.0f64; npts * 11];
        match self.type_ {
            etype::EBB => bbemis(&nu[..npts], &self.tcgs[..npts], kb.as_chunks_mut().0),
            etype::EFBB => fbbemis(
                &nu[..npts],
                &self.tcgs[..npts],
                self.fcol,
                kb.as_chunks_mut().0,
            ),
            etype::EBBPOL => fbbpolemis(
                &nu[..npts],
                &self.tcgs[..npts],
                &mut self.fcol,
                &self.cosne[..npts],
                atmosphere,
                kb.as_chunks_mut().0,
            ),
            etype::ERHO => rhoemis(
                &self.ncgs[..npts],
                &self.rshift[..npts],
                kb.as_chunks_mut().0,
            ),
            etype::EPOLSYNCHTH | etype::EPOLSYNCHSYMTH => {
                let fit = if self.type_ == etype::EPOLSYNCHTH {
                    polsynchth
                } else {
                    sympolemisth
                };
                let out = fit(nu, &self.ncgs, &self.bcgs, &self.tcgs, &self.incang);
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::ESYNCHTHAV => {
                let out = synchemis(nu, &self.ncgs, &self.bcgs, &self.tcgs);
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::EPOLSYNCHPL => {
                let out = polsynchpl(
                    nu,
                    &self.ncgsnth,
                    &self.bcgs,
                    &self.incang,
                    &self.p,
                    &self.gmin,
                    self.gmax,
                );
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::ESYNCHPL => {
                let out = synchpl(
                    nu,
                    &self.ncgsnth,
                    &self.bcgs,
                    &self.incang,
                    &self.p,
                    &self.gmin,
                    self.gmax,
                );
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::EBINS | etype::EHYBRIDTHBINS => {
                let grid = self
                    .electron_bins
                    .as_ref()
                    .expect("binned emissivity requires an electron spectrum");
                let thermal = (self.type_ == etype::EHYBRIDTHBINS)
                    .then(|| synchemis(nu, &self.ncgs, &self.bcgs, &self.tcgs));
                for (i, spectrum) in self.bin_density.chunks_exact(grid.len()).enumerate() {
                    let (j, alpha) =
                        grid.coefficients(nu[i], self.bcgs[i], self.incang[i], spectrum);
                    kb[i * 11] = j + thermal.as_ref().map_or(0.0, |t| t[i][0]);
                    kb[i * 11 + 4] = alpha + thermal.as_ref().map_or(0.0, |t| t[i][4]);
                }
            }
            etype::ESYNCHTHAVNOABS => {
                // synchemisnoabs: synchemis then zero the absorption columns
                let mut out = synchemis(nu, &self.ncgs, &self.bcgs, &self.tcgs);
                for row in out.iter_mut() {
                    for c in 4..11 {
                        row[c] = 0.0;
                    }
                }
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::EBREMS => {
                let out = brememis_heroic(nu, &self.ncgs, &self.tcgs);
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::ESYNCHTHBREMS => {
                let a = synchemis(nu, &self.ncgs, &self.bcgs, &self.tcgs);
                let b = brememis_heroic(nu, &self.ncgs, &self.tcgs);
                for i in 0..npts {
                    for c in 0..11 {
                        kb[i * 11 + c] = a[i][c] + b[i][c];
                    }
                }
            }
            etype::EHYBRIDTHPL | etype::EHYBRIDTH | etype::EHYBRIDPL => {
                let kth = polsynchth(nu, &self.ncgs, &self.bcgs, &self.tcgs, &self.incang);
                let kpl = polsynchpl(
                    nu,
                    &self.ncgsnth,
                    &self.bcgs,
                    &self.incang,
                    &self.p,
                    &self.gmin,
                    self.gmax,
                );
                for i in 0..npts {
                    for c in 0..11 {
                        let sum = kth[i][c] + kpl[i][c];
                        // cols 0-3 = emission, cols 4-10 = absorption
                        kb[i * 11 + c] = match self.type_ {
                            etype::EHYBRIDTHPL => sum,
                            etype::EHYBRIDTH => {
                                if c < 4 {
                                    kth[i][c]
                                } else {
                                    sum
                                }
                            }
                            _ => {
                                if c < 4 {
                                    kpl[i][c]
                                } else {
                                    sum
                                }
                            }
                        };
                    }
                }
            }
            etype::EMAXJUTT => {
                let out = calc_maxjutt(
                    nu,
                    &self.ncgs,
                    &self.bcgs,
                    &self.tcgs,
                    &self.incang,
                    otherargs.unwrap_or(&self.otherargs),
                );
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::EMAXCOMP => {
                let out = calc_maxcomp(
                    nu,
                    &self.ncgs,
                    &self.bcgs,
                    &self.tcgs,
                    &self.incang,
                    otherargs.unwrap_or(&self.otherargs),
                );
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            etype::EINTERP => {
                let out = interpemis_noabs(nu, &self.freqarr, &self.fnu);
                for (i, row) in out.iter().enumerate() {
                    kb[i * 11..i * 11 + 11].copy_from_slice(row);
                }
            }
            _ => {
                panic!(
                    "calc_emissivity: emissivity type {} not yet ported",
                    self.type_
                );
            }
        }
        // upstream polsynchemis_wrapper: for neq==4, j = K(:,1:4) and
        // K = K(:,5:11); for neq==1, j = K(:,1) and K(:,1) = K(:,5)
        for i in 0..npts {
            if self.neq == 4 {
                for q in 0..4 {
                    self.j[i * 4 + q] = kb[i * 11 + q];
                }
                // Fortran writes only the selected columns of the existing
                // per-ray buffer, before rotating the polarization basis.
                for (q, &enabled) in selected.iter().enumerate() {
                    if enabled {
                        self.kcoef[i * self.nk + q] = kb[i * 11 + 4 + q];
                    }
                }
            } else {
                self.j[i] = kb[i * 11];
                self.kcoef[i] = kb[i * 11 + 4];
            }
        }
    }
}

/// Upstream `rotate_emis`: rotate Q/U emission and transfer coefficients by
/// the comoving-frame angle.
pub fn rotate_emis(e: &mut Emis, s2xi: &[f64], c2xi: &[f64]) {
    let n = e.npts;
    for i in 0..n {
        let jq = e.j[i * e.neq + 1];
        let ju = e.j[i * e.neq + 2];
        let aq = e.kcoef[i * e.nk + 1];
        let au = e.kcoef[i * e.nk + 2];
        let rhoq = e.kcoef[i * e.nk + 4];
        let rhou = e.kcoef[i * e.nk + 5];
        e.j[i * e.neq + 1] = c2xi[i] * jq - s2xi[i] * ju;
        e.j[i * e.neq + 2] = s2xi[i] * jq + c2xi[i] * ju;
        e.kcoef[i * e.nk + 1] = c2xi[i] * aq - s2xi[i] * au;
        e.kcoef[i * e.nk + 2] = s2xi[i] * aq + c2xi[i] * au;
        e.kcoef[i * e.nk + 4] = c2xi[i] * rhoq - s2xi[i] * rhou;
        e.kcoef[i * e.nk + 5] = s2xi[i] * rhoq + c2xi[i] * rhou;
    }
}

/// Three-argument upstream `invariant_emis` (the `invariant_intensity` overload).
/// For a surface ray the redshift acts only on the emitted Stokes vector.
pub fn invariant_emis(e: &mut Emis, g: &[f64], npow: i32) {
    for (row, &redshift) in e.j.chunks_exact_mut(e.neq).zip(g) {
        for value in row {
            *value *= redshift.powi(npow);
        }
    }
}

/// The two-argument upstream `invariant_emis` (`j *= g^2`, `K /= g`).
pub fn invariant_emis_g2(e: &mut Emis, g: &[f64]) {
    let n = e.npts;
    for i in 0..n {
        for q in 0..e.neq {
            // The intermediate j*g can stay finite even when g*g overflows.
            let j = &mut e.j[i * e.neq + q];
            *j = (*j * g[i]) * g[i];
        }
        for q in 0..e.nk {
            e.kcoef[i * e.nk + q] /= g[i];
        }
    }
}

/// Assign blackbody temperatures. Use [`Emis::assign_plasma`] for full model assignment.
pub fn assign_emis_params(e: &mut Emis, tcgs: &[f64]) {
    e.assign_params(tcgs);
}

/// Set every emission component to one and clear every transfer coefficient.
pub fn lambda(e: &mut Emis) {
    e.j.fill(1.0);
    e.kcoef.fill(0.0);
}

/// Evaluate the original standalone synchrotron wrapper and write all coefficients.
pub fn polsynchemis_wrapper(nu: &[f64], e: &mut Emis) -> Result<(), &'static str> {
    match e.type_ {
        etype::EHYBRIDTHPL
        | etype::EHYBRIDTH
        | etype::EHYBRIDPL
        | etype::EPOLSYNCHTH
        | etype::EPOLSYNCHPL
        | etype::ESYNCHPL => {
            e.calc_emissivity(nu);
            Ok(())
        }
        _ => Err("polsynchemis_wrapper requires a thermal, power-law or hybrid synchrotron model"),
    }
}

/// Upstream `calc_emissivity`.
pub fn calc_emissivity(nu: &[f64], e: &mut Emis, ep: &EmisParams) {
    e.calc_coefficients(
        nu,
        ep.coefficient_mask.as_ref().unwrap_or(&[true; 7]),
        None,
        ep.otherargs.as_deref(),
    );
}

/// Density emissivity including the redshift factor for frequency integration.
pub fn rhoemis(density: &[f64], redshift: &[f64], out: &mut [[f64; 11]]) {
    assert_eq!(out.len(), density.len());
    assert_eq!(out.len(), redshift.len());
    for (i, row) in out.iter_mut().enumerate() {
        *row = [0.; 11];
        row[0] = density[i] * redshift[i];
    }
}

/// Unpolarized Planck intensity for one observing frequency per plasma sample.
pub fn bbemis(nu: &[f64], temperature: &[f64], out: &mut [[f64; 11]]) {
    fbbemis(nu, temperature, 1., out);
}

/// Color-corrected unpolarized blackbody. All eleven coefficients are assigned.
pub fn fbbemis(nu: &[f64], temperature: &[f64], fcol: f64, out: &mut [[f64; 11]]) {
    assert_eq!(out.len(), nu.len());
    assert_eq!(out.len(), temperature.len());
    let scale = fcol.powf(-4.);
    for (i, row) in out.iter_mut().enumerate() {
        *row = [0.; 11];
        row[0] = scale * planck_at(temperature[i] * fcol, nu[i]);
    }
}

/// Polarized blackbody using a Chandrasekhar atmosphere. The native routine
/// sets the caller's color factor to 1.8, including on an empty ray.
pub fn fbbpolemis(
    nu: &[f64],
    temperature: &[f64],
    fcol: &mut f64,
    cosine: &[f64],
    atmosphere: Option<&ChandraTableF32>,
    out: &mut [[f64; 11]],
) {
    assert_eq!(out.len(), cosine.len());
    *fcol = 1.8;
    fbbemis(nu, temperature, *fcol, out);
    for (row, &mu) in out.iter_mut().zip(cosine) {
        let (intensity, polarization) = atmosphere.map_or_else(
            || interp_chandra_tab24_f32(mu as f32),
            |table| table.interpolate(mu as f32),
        );
        row[0] *= f64::from(intensity);
        row[1] = row[0] * f64::from(polarization);
    }
}

/// Upstream `interpemis_noabs` (emis.f90): log-log interpolate the per-point
/// flux table (`jnu`, point-major/freq-fastest) at each emitted frequency
/// `nu[i]`, returning the emissivity in column 0 (no absorption).
///
/// Documented edge deviation: for `nu` below the table grid the upstream
/// index becomes 0 and reads out of bounds (undefined); we clamp to the
/// first segment instead. Above the grid both use the last segment.
pub fn interpemis_noabs(nu: &[f64], freqarr: &[f64], jnu: &[f64]) -> Vec<[f64; 11]> {
    let mut out = vec![[0.; 11]; nu.len()];
    interpemis_noabs_into(nu, freqarr, jnu, &mut out);
    out
}

/// Write tabulated emissivity into the intensity column of an existing buffer.
pub fn interpemis_noabs_into(nu: &[f64], freqarr: &[f64], jnu: &[f64], out: &mut [[f64; 11]]) {
    interpolate_column(nu, freqarr, jnu, out, 0);
}

/// Upstream tabulated emission and absorption. Other coefficient columns retain
/// their caller-provided values, as in the original intent(inout) array.
pub fn interpemis(nu: &[f64], freqarr: &[f64], jnu: &[f64], anu: &[f64], out: &mut [[f64; 11]]) {
    interpolate_column(nu, freqarr, jnu, out, 0);
    interpolate_column(nu, freqarr, anu, out, 4);
}

fn interpolate_column(
    nu: &[f64],
    freqarr: &[f64],
    table: &[f64],
    out: &mut [[f64; 11]],
    column: usize,
) {
    assert_eq!(out.len(), nu.len());
    let nf = freqarr.len();
    assert!(nf > 0);
    assert_eq!(table.len(), nu.len() * nf);
    let logj: Vec<f64> = table
        .iter()
        .map(|v| if *v > 0.0 { v.ln() } else { -500.0 })
        .collect();
    if nf < 2 {
        for (i, row) in out.iter_mut().enumerate() {
            row[column] = table[i * nf];
        }
        return;
    }
    let l0 = freqarr[0].ln();
    let ln1 = freqarr[nf - 1].ln();
    for (i, row) in out.iter_mut().enumerate() {
        let x = nu[i].ln();
        let mut iff = ((x - l0) / (ln1 - l0) * ((nf - 1) as f64)).floor() as i32 + 1;
        // upstream merge(merge(iff,0,iff>0),nf-1,iff<(nf-1)), then clamp to a
        // valid segment (see the doc comment for the low-frequency deviation)
        iff = if iff < (nf - 1) as i32 {
            iff.max(0)
        } else {
            (nf - 1) as i32
        };
        iff = iff.clamp(1, (nf - 1) as i32);
        let (i0, i1) = ((iff - 1) as usize, iff as usize);
        // upstream computes yix/xix/jslope/yy and exp in SINGLE precision
        // (`real`, not `real(8)`); logj and the frequency logs are f64 and are
        // narrowed on assignment.
        let yix = logj[i * nf + i0] as f32;
        let yix1 = logj[i * nf + i1] as f32;
        let xix = freqarr[i0].ln() as f32;
        let xix1 = freqarr[i1].ln() as f32;
        let xx = x as f32;
        let jslope = (yix1 - yix) / (xix1 - xix);
        let yy = yix + jslope * (xx - xix);
        row[column] = yy.exp() as f64;
    }
}
