//! Fluid model dispatch and data types.
//!
//! Direct translation of `fluid.f90` (upstream GRTRANS): model constants,
//! the `fluid` / `fluid_args` / `source_params` types, and the per-model
//! `get_*_fluidvars` / `convert_fluidvars_*` dispatchers.
//!
//! Upstream keeps per-model data in module globals (`mbh`, `rin`, ...).
//! The Rust port makes that state explicit in [`LoadedFluid`], which the
//! driver creates once (`load_fluid_model`) and mutates while tracing rays
//! (`get_fluid_vars`).

use crate::models::ffjet::{self, FfjetData};
use crate::models::harm::{self, HarmData};
use crate::models::hotspot::{self, HotspotState};
use crate::models::numdisk::Numdisk;
use crate::models::phatdisk::{self, PhatdiskState};
use crate::models::powerlaw::{self, PowerlawState};
use crate::models::sariaf::{self, SariafState};
use crate::models::schnittman::{self, SchnittmanState};
use crate::models::sphacc;
use crate::models::thindisk::{self, ThindiskState};
use crate::models::toy::{self, ToyState};
use crate::models::{harm3d, harmpi, iharm, koral, mb09, thickdisk};
use grtrans_core::four_vector::FourVector;
use std::sync::Arc;

/// Upstream model constants (`fluid.f90` lines 40-43).
pub mod model {
    pub const DUMMY: i32 = 0;
    pub const SPHACC: i32 = 1;
    pub const THINDISK: i32 = 2;
    pub const RIAF: i32 = 3;
    pub const HOTSPOT: i32 = 4;
    pub const PHATDISK: i32 = 5;
    pub const SCHNITTMAN: i32 = 6;
    pub const HARM: i32 = 12;
    pub const FFJET: i32 = 13;
    pub const NUMDISK: i32 = 14;
    pub const THICKDISK: i32 = 15;
    pub const MB09: i32 = 16;
    pub const SARIAF: i32 = 17;
    pub const POWERLAW: i32 = 18;
    pub const HARM3D: i32 = 19;
    pub const HARMPI: i32 = 20;
    pub const TOY: i32 = 21;
    pub const KORAL: i32 = 22;
    pub const KORALNTH: i32 = 23;
    pub const KORAL3D: i32 = 25;
    pub const KORAL3D_DISK: i32 = 26;
    pub const KORAL3D_TOPJET: i32 = 27;
    pub const KORAL3D_BOTJET: i32 = 28;
    pub const IHARM: i32 = 29;
}

/// Upstream `fluid_args`.
#[derive(Clone, Debug)]
pub struct FluidArgs {
    pub dfile: String,
    pub hfile: String,
    pub gfile: String,
    pub sim: String,
    pub nt: i32,
    pub indf: i32,
    pub nfiles: i32,
    pub jonfix: i32,
    pub nw: i32,
    pub nfreq_tab: i32,
    pub nr: i32,
    pub offset: i32,
    pub dindf: i32,
    pub magcrit: i32,
    pub bl06: i32,
    pub rspot: f64,
    pub r0spot: f64,
    pub n0spot: f64,
    pub tscl: f64,
    pub rscl: f64,
    pub wmin: f64,
    pub wmax: f64,
    pub fmin: f64,
    pub fmax: f64,
    pub rmax: f64,
    pub sigt: f64,
    pub fcol: f64,
    pub mdot: f64,
    pub mbh: f64,
    pub nscl: f64,
    pub nnthscl: f64,
    pub nnthp: f64,
    pub beta: f64,
    pub np: f64,
    pub tp: f64,
    pub rin: f64,
    pub rout: f64,
    pub thin: f64,
    pub thout: f64,
    pub phiin: f64,
    pub phiout: f64,
    pub scalefac: f64,
    pub sigcut: f64,
}

impl Default for FluidArgs {
    fn default() -> Self {
        // defaults matching grtrans_batch.py init()
        FluidArgs {
            dfile: String::new(),
            hfile: String::new(),
            gfile: String::new(),
            sim: String::new(),
            nt: 1,
            indf: 1,
            nfiles: 1,
            jonfix: 1,
            nw: 500,
            nfreq_tab: 100,
            nr: 500,
            offset: 0,
            dindf: 1,
            magcrit: 0,
            bl06: 0,
            rspot: 1.5,
            r0spot: 6.0,
            n0spot: 1e4,
            tscl: 1.0,
            rscl: 6.0,
            wmin: 1e-4,
            wmax: 1e4,
            fmin: 3.33e16,
            fmax: 9e19,
            rmax: 1e4,
            sigt: 0.4,
            fcol: 1.7,
            mdot: 0.1,
            mbh: 10.0,
            nscl: 3e7,
            nnthscl: 8e4,
            nnthp: 2.9,
            beta: 10.0,
            np: 0.0,
            tp: 0.0,
            rin: -1.0,
            rout: 1e8,
            thin: -10.0,
            thout: 10.0,
            phiin: 0.0,
            phiout: 1e4,
            scalefac: 1.0,
            sigcut: 1e10,
        }
    }
}

/// Upstream `source_params`.
#[derive(Clone, Debug, Default)]
pub struct SourceParams {
    pub nfac: f64,
    pub bfac: f64,
    pub mbh: f64,
    pub mdot: f64,
    pub p1: f64,
    pub p2: f64,
    pub gmax: f64,
    pub gminval: f64,
    pub jetalphaval: f64,
    pub muval: f64,
    pub sigcut: f64,
    pub gmin: Vec<f64>,
    pub jetalpha: Vec<f64>,
    pub mu: Vec<f64>,
    pub type_: i32,
}

pub const CONSTANT_SOURCE: i32 = 0;
pub const TAIL_SOURCE: i32 = 1;

struct TailFit {
    linear: f64,
    inverse: f64,
}
impl TailFit {
    fn new(p: f64, eta: f64) -> Self {
        // The fit coefficients are default REAL literals widened to double in Fortran.
        let (linear, inverse) = if p == 3.5 {
            let sinusoid = 0.121815691108_f32 as f64;
            // c76cb11 assigns the linear sine coefficients twice and leaves
            // the inverse sine coefficients undefined. Use zero for that term.
            (
                16.0797900684_f32 as f64
                    - 13.5593749125_f32 as f64 * eta.powf(0.276589155355_f32 as f64)
                    + sinusoid * (eta * sinusoid + sinusoid).sin(),
                0.722506578136_f32 as f64
                    + 151.597731214_f32 as f64 * eta.powf(6.53997654139_f32 as f64),
            )
        } else {
            (
                21.38307186_f32 as f64 - 16.7811712_f32 as f64 * eta.powf(0.15128533_f32 as f64),
                0.74798712_f32 as f64
                    + 0.62609462_f32 as f64 * eta.powf(0.81567379_f32 as f64)
                    + 0.00638946501_f32 as f64
                        * (eta * (-16.8034428_f32 as f64) + 3.72208398_f32 as f64).sin(),
            )
        };
        Self { linear, inverse }
    }
    fn evaluate(&self, p: f64, theta: f64, eta: f64) -> (f64, f64) {
        let sqrt2 = std::f64::consts::SQRT_2;
        let raw = (theta * self.linear + self.inverse).max(1.0);
        let atheta = theta
            * (3.0 / sqrt2)
            * (sqrt2.ln()
                * (0.52624783_f32 as f64 * (theta / 0.5668090982352612_f32 as f64).ln()).tanh())
            .exp();
        let fraction = eta * atheta * ((p - 2.0) / (p - 1.0)) * raw.powf(p - 2.0);
        (raw, fraction)
    }
}

/// Standalone calcgmin.f90 fit. Each temperature can have its own energy fraction.
pub fn calc_gmin(p: f64, theta: &[f64], etas: &[f64]) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(theta.len(), etas.len());
    theta
        .iter()
        .zip(etas)
        .map(|(&t, &eta)| TailFit::new(p, eta).evaluate(p, t, eta))
        .unzip()
}

impl SourceParams {
    /// Parse the two named source prescriptions used by GRTRANS.
    pub fn source_type(name: &str) -> Result<i32, String> {
        match name.trim_end() {
            "const" => Ok(CONSTANT_SOURCE),
            "tail" => Ok(TAIL_SOURCE),
            _ => Err(format!("unsupported source type stype={name:?}")),
        }
    }

    /// Allocate the per-point source arrays for a newly sampled ray.
    pub fn initialize_points(&mut self, count: usize) {
        self.gmin.resize(count, 0.);
        self.jetalpha.resize(count, 0.);
        self.mu.resize(count, 0.);
    }

    /// Discard per-ray values while retaining the source prescription.
    pub fn release_points(&mut self) {
        self.gmin = Vec::new();
        self.jetalpha = Vec::new();
        self.mu = Vec::new();
    }

    /// Apply the source prescription to an already converted plasma in CGS.
    pub fn assign_plasma(&mut self, density: &[f64], temp: &[f64], nonthermal: &mut [f64]) {
        assert_eq!(density.len(), temp.len());
        assert_eq!(density.len(), nonthermal.len());
        self.initialize_points(density.len());
        self.jetalpha.fill(self.jetalphaval);
        self.mu.fill(self.muval);
        if self.type_ == TAIL_SOURCE {
            self.gmin = self.assign_tail(density, temp, nonthermal);
        } else {
            self.gmin.fill(self.gminval);
        }
    }

    /// Apply the thermal-to-power-law fit from calcgmin.f90 and the density
    /// normalization from fluid.f90 to a single geodesic.
    pub fn assign_tail(
        &self,
        density: &[f64],
        temperature: &[f64],
        nonthermal: &mut [f64],
    ) -> Vec<f64> {
        use grtrans_core::constants::{C, K, M};
        let eta = self.jetalphaval;
        let fit = TailFit::new(self.p2, eta);
        assert_eq!(density.len(), temperature.len());
        assert_eq!(density.len(), nonthermal.len());
        temperature
            .iter()
            .zip(density)
            .zip(nonthermal)
            .map(|((&temp, &n), nth)| {
                let theta = self.muval * K * temp / M / C / C;
                let (raw, fraction) = fit.evaluate(self.p2, theta, eta);
                let (gmin, correction) = if raw <= self.gmax {
                    (raw, 1.0)
                } else {
                    let cutoff = self.gmax / 2.0;
                    (cutoff, (cutoff / raw).powf(self.p2 - 2.0))
                };
                *nth = if fraction > 0.0 {
                    correction * (fraction * n * gmin.powf(1.0 - self.p2))
                } else {
                    0.0
                };
                gmin
            })
            .collect()
    }
}

/// Per-model persistent state (upstream module globals).
#[derive(Clone, Debug, Default)]
pub enum ModelState {
    #[default]
    None,
    Thindisk(ThindiskState),
    Numdisk(Arc<Numdisk>),
    Ffjet(Arc<FfjetData>),
    Sphacc,
    Powerlaw(PowerlawState),
    Harm(Arc<HarmData>),
    Koral(Arc<koral::Series>),
    Harmpi(Arc<harmpi::Series>),
    Thickdisk(Arc<thickdisk::Series>),
    Mb09(Arc<mb09::Series>),
    Iharm(Arc<iharm::Series>),
    Harm3d(Arc<harm3d::Snapshot>),
    Harm3dSeries(Arc<harm3d::Series>),
    HarmSeries(Arc<harm::HarmSeries>),
    Sariaf(SariafState),
    Phatdisk(Arc<PhatdiskState>),
    Hotspot(HotspotState),
    Schnittman(SchnittmanState),
    Toy(ToyState),
}

/// Result of `load_fluid_model`: the model name and its persistent state.
#[derive(Clone, Debug, Default)]
pub struct LoadedFluid {
    pub name: String,
    pub state: ModelState,
}

impl LoadedFluid {
    /// Advance this model's observer time, as in Fortran `advance_fluid_timestep`.
    /// Snapshot series keep their full timestep precision. Both analytic hotspots
    /// receive a single-precision increment. Static models retain their state.
    /// For a rolling window of one HARM or HARM3D dump, use [`load_harm_series`]
    /// or [`load_harm3d_series`].
    pub fn advance(&mut self, dt: f64) -> Result<(), String> {
        match &mut self.state {
            ModelState::Harmpi(series) => Arc::make_mut(series).advance(dt),
            ModelState::Thickdisk(series) => Arc::make_mut(series).advance(dt),
            ModelState::Mb09(series) => Arc::make_mut(series).advance(dt),
            ModelState::Iharm(series) => Arc::make_mut(series).advance(dt),
            ModelState::Koral(series) => Arc::make_mut(series).advance(dt),
            ModelState::HarmSeries(series) => Arc::make_mut(series).advance(dt),
            ModelState::Harm3dSeries(series) => Arc::make_mut(series).advance(dt),
            ModelState::Hotspot(spot) => {
                spot.advance(dt as f32);
                Ok(())
            }
            ModelState::Schnittman(spot) => {
                spot.advance(dt as f32);
                Ok(())
            }
            _ => Ok(()),
        }
    }
}

/// Upstream `fluid`.
#[derive(Clone, Debug)]
pub struct Fluid {
    pub model: i32,
    pub nfreq: usize,
    pub nrelbin: usize,
    /// Electron densities per unit gamma, point-major with bins varying fastest.
    pub nnth: Vec<f32>,
    pub rin: f32,
    pub bingammamin: f32,
    pub bingammamax: f32,
    pub sigcut: f32,
    pub gamma: f32,
    /// For THINDISK this stores the temperature T (upstream comment: "rho is
    /// used to store T for thindisk")
    pub rho: Vec<f32>,
    pub p: Vec<f32>,
    pub bmag: Vec<f32>,
    pub rho2: Vec<f32>,
    pub be: Vec<f32>,
    pub kela: Vec<f32>,
    pub kel_extra: [Vec<f32>; 3],
    /// per-point flux table for PHATDISK (point-major, freq-fastest)
    pub fnu: Vec<f32>,
    /// frequency grid for PHATDISK / INTERP
    pub freq_tab: Vec<f32>,
    pub u: Vec<FourVector>,
    pub b: Vec<FourVector>,
    pub npts: usize,
}

impl Fluid {
    /// Return the PHATDISK point-major flux samples and their frequencies in double precision.
    pub fn phatdisk_spectrum(&self) -> (Vec<f64>, Vec<f64>) {
        (
            self.fnu.iter().copied().map(f64::from).collect(),
            self.freq_tab.iter().copied().map(f64::from).collect(),
        )
    }

    /// KORAL already stores number density per unit Lorentz factor in CGS.
    /// Bins vary fastest within each point, including cells excluded by a disk or jet mask.
    pub fn bin_densities_cgs(&self) -> Vec<f64> {
        self.nnth.iter().copied().map(f64::from).collect()
    }

    pub fn empty() -> Self {
        Fluid {
            model: model::DUMMY,
            nfreq: 0,
            nrelbin: 0,
            nnth: Vec::new(),
            rin: 0.0,
            bingammamin: 1.0,
            bingammamax: 1.0,
            sigcut: 1e10,
            gamma: 0.0,
            rho: Vec::new(),
            p: Vec::new(),
            bmag: Vec::new(),
            rho2: Vec::new(),
            be: Vec::new(),
            kela: Vec::new(),
            kel_extra: Default::default(),
            fnu: Vec::new(),
            freq_tab: Vec::new(),
            u: Vec::new(),
            b: Vec::new(),
            npts: 0,
        }
    }
}

/// Upstream `initialize_fluid_model`.
pub fn initialize_fluid_model(loaded: &LoadedFluid, nup: usize) -> Fluid {
    let mut f = Fluid::empty();
    f.npts = nup;
    f.u = vec![FourVector::flat([0.0; 4]); nup];
    f.b = vec![FourVector::flat([0.0; 4]); nup];
    f.rho = vec![0.0; nup];
    match loaded.name.as_str() {
        "NUMDISK" => f.model = model::NUMDISK,
        "THINDISK" => {
            f.model = model::THINDISK;
        }
        "FFJET" => {
            f.model = model::FFJET;
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
        }
        "SPHACC" => {
            f.model = model::SPHACC;
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
        }
        "POWERLAW" => {
            f.model = model::POWERLAW;
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
            f.rho2 = vec![0.0; nup];
        }
        "KORAL" | "KORALNTH" | "KORAL3D" | "KORAL3D_DISK" | "KORAL3D_TOPJET" | "KORAL3D_BOTJET" => {
            f.model = match loaded.name.as_str() {
                "KORAL3D" => model::KORAL3D,
                "KORAL3D_DISK" => model::KORAL3D_DISK,
                "KORAL3D_TOPJET" => model::KORAL3D_TOPJET,
                "KORAL3D_BOTJET" => model::KORAL3D_BOTJET,
                _ => model::KORAL,
            };
            if let ModelState::Koral(series) = &loaded.state {
                series.prepare_electron_bins(&mut f, nup);
            }
            if f.model != model::KORAL {
                f.be = vec![0.0; nup];
            }
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
        }
        "HARM" | "HARM3D" | "IHARM" | "MB09" | "HARMPI" | "THICKDISK" => {
            f.model = match loaded.name.as_str() {
                "HARM" => model::HARM,
                "IHARM" => model::IHARM,
                "MB09" => model::MB09,
                "THICKDISK" => model::THICKDISK,
                "HARMPI" => model::HARMPI,
                _ => model::HARM3D,
            };
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
        }
        "SARIAF" => {
            f.model = model::SARIAF;
            f.bmag = vec![0.0; nup];
            f.p = vec![0.0; nup];
            f.rho2 = vec![0.0; nup];
        }
        "PHATDISK" => {
            f.model = model::PHATDISK;
        }
        "HOTSPOT" => {
            f.model = model::HOTSPOT;
            f.bmag = vec![0.0; nup];
        }
        "SCHNITTMAN" => {
            f.model = model::SCHNITTMAN;
            f.bmag = vec![0.0; nup];
        }
        "TOY" => {
            f.model = model::TOY;
            f.bmag = vec![0.0; nup];
        }
        _ => {
            f.model = model::DUMMY;
        }
    }
    f
}

/// Upstream `load_fluid_model` (only the ported models act).
pub fn load_fluid_model(fname: &str, a: f64, args: &FluidArgs) -> LoadedFluid {
    try_load_fluid_model(fname, a, args).unwrap_or_else(|err| panic!("{err}"))
}

pub fn try_load_fluid_model(fname: &str, a: f64, args: &FluidArgs) -> Result<LoadedFluid, String> {
    Ok(match fname {
        "NUMDISK" => {
            let path = std::path::Path::new(&args.dfile);
            let disk = Numdisk::read(path, args.tscl as f32, args.rscl as f32)
                .map_err(|err| format!("could not load NUMDISK table {}: {err}", path.display()))?;
            LoadedFluid {
                name: fname.into(),
                state: ModelState::Numdisk(Arc::new(disk)),
            }
        }
        "THINDISK" => {
            let mut state = ThindiskState::default();
            thindisk::init_thindisk(
                &mut state,
                a as f32,
                args.mdot as f32,
                args.mbh as f32,
                args.rin as f32,
                args.rout as f32,
            );
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Thindisk(state),
            }
        }
        "SPHACC" => LoadedFluid {
            name: fname.to_string(),
            state: ModelState::Sphacc,
        },
        "HARM" if args.nt != 1 => load_harm_series_for_camera(args, Some(a))?,
        "KORAL3D" | "KORAL3D_DISK" | "KORAL3D_TOPJET" | "KORAL3D_BOTJET" => LoadedFluid {
            name: fname.to_string(),
            state: ModelState::Koral(Arc::new(koral::Series::load_volume(args, a)?)),
        },
        "KORAL" | "KORALNTH" => LoadedFluid {
            name: fname.to_owned(),
            state: ModelState::Koral(Arc::new(koral::Series::load(args, a, fname == "KORALNTH")?)),
        },
        "HARMPI" => LoadedFluid {
            name: fname.into(),
            state: ModelState::Harmpi(Arc::new(harmpi::Series::load(args, a)?)),
        },
        "THICKDISK" => LoadedFluid {
            name: fname.into(),
            state: ModelState::Thickdisk(Arc::new(thickdisk::Series::load(args, a)?)),
        },
        "MB09" => LoadedFluid {
            name: fname.into(),
            state: ModelState::Mb09(Arc::new(mb09::Series::load(args, a)?)),
        },
        "IHARM" => LoadedFluid {
            name: fname.into(),
            state: ModelState::Iharm(Arc::new(iharm::Series::load(args, a)?)),
        },
        "HARM3D" if args.nt != 1 => load_harm3d_series(args, a)?,
        "HARM3D" => LoadedFluid {
            name: fname.to_string(),
            state: ModelState::Harm3d(Arc::new(harm3d::Snapshot::load(args, a)?)),
        },
        "HARM" => {
            // upstream reads dfile + a 3-digit snapshot index (indf)
            let path = format!("{}{:03}", args.dfile, args.indf);
            let data = harm::read_harm_snapshot(
                std::path::Path::new(&path),
                harm::Header::from_path(&args.hfile)?,
                Some(a),
            )?;
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Harm(Arc::new(data)),
            }
        }
        "SARIAF" => {
            let mut state = SariafState::default();
            sariaf::init_sariaf(
                &mut state,
                args.nscl as f32,
                args.tscl as f32,
                args.nnthscl as f32,
                args.nnthp as f32,
                args.beta as f32,
                args.bl06,
            );
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Sariaf(state),
            }
        }
        "TOY" => {
            let mut state = ToyState::default();
            toy::init_toy(&mut state, args.nscl, args.tscl, args.beta, args.bl06);
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Toy(state),
            }
        }
        "SCHNITTMAN" => {
            let mut state = SchnittmanState::default();
            schnittman::init_schnittman_hotspot(&mut state, args.rspot, args.r0spot, args.n0spot);
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Schnittman(state),
            }
        }
        "HOTSPOT" => {
            let mut state = HotspotState::default();
            hotspot::init_hotspot(&mut state, args.rspot, args.r0spot, args.n0spot, args.bl06);
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Hotspot(state),
            }
        }
        "PHATDISK" => {
            let thin = crate::models::thindisk::ThindiskState {
                mbh: args.mbh as f32,
                mdot: args.mdot as f32,
                rin: args.rin as f32,
                rout: args.rout as f32,
            };
            let mut state = PhatdiskState::new(thin);
            state.nw = args.nw;
            state.wmin = args.wmin as f32;
            state.wmax = args.wmax as f32;
            state.nfreq_tab = args.nfreq_tab;
            state.fmin = args.fmin as f32;
            state.fmax = args.fmax as f32;
            state.rmax = args.rmax as f32;
            state.nr = args.nr;
            state.sigt = args.sigt as f32;
            state.fcol = args.fcol as f32;
            phatdisk::init_phatdisk(&mut state, a as f32);
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Phatdisk(Arc::new(state)),
            }
        }
        "POWERLAW" => {
            let mut state = PowerlawState::default();
            powerlaw::init_powerlaw(
                &mut state,
                args.nscl as f32,
                args.tscl as f32,
                args.nnthscl as f32,
                args.nnthp as f32,
                args.beta as f32,
                args.np as f32,
                args.tp as f32,
                args.rin as f32,
                args.rout as f32,
                args.thin as f32,
                args.thout as f32,
                args.phiin as f32,
                args.phiout as f32,
            );
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Powerlaw(state),
            }
        }
        "FFJET" => {
            let data = ffjet::read_ffjet(std::path::Path::new(&args.dfile))
                .map_err(|error| format!("cannot read FFJET dump {}: {error}", args.dfile))?;
            LoadedFluid {
                name: fname.to_string(),
                state: ModelState::Ffjet(Arc::new(data)),
            }
        }
        _ => LoadedFluid {
            name: fname.to_string(),
            state: ModelState::None,
        },
    })
}

/// Standalone KORAL3D with nonthermal electron-bin interpolation enabled.
pub fn load_koral3d_binned_series(args: &FluidArgs, spin: f64) -> Result<LoadedFluid, String> {
    Ok(LoadedFluid {
        name: "KORAL3D".into(),
        state: ModelState::Koral(Arc::new(koral::Series::load_binned_volume(args, spin)?)),
    })
}

pub fn load_harm3d_series(args: &FluidArgs, spin: f64) -> Result<LoadedFluid, String> {
    Ok(LoadedFluid {
        name: "HARM3D".into(),
        state: ModelState::Harm3dSeries(Arc::new(harm3d::Series::load(args, spin)?)),
    })
}

pub fn load_harm_series(args: &FluidArgs) -> Result<LoadedFluid, String> {
    load_harm_series_for_camera(args, None)
}

/// Load a HARM snapshot window and check its grid against the optional camera spin.
pub fn load_harm_series_for_camera(
    args: &FluidArgs,
    spin: Option<f64>,
) -> Result<LoadedFluid, String> {
    Ok(LoadedFluid {
        name: "HARM".into(),
        state: ModelState::HarmSeries(Arc::new(harm::HarmSeries::with_header(
            &args.dfile,
            args.indf,
            args.nt,
            harm::Header::from_path(&args.hfile)?,
            spin,
        )?)),
    })
}

/// The scalar overload in c76cb11 leaves the caller's fluid state untouched.
/// To evaluate one sample, pass one-element slices to [`get_fluid_vars`].
pub fn get_fluid_vars_single(_x: &FourVector, _k: &FourVector, _a: f64, _f: &mut Fluid) {}

/// Fill fluid variables along a ray using the upstream array dispatch.
pub fn get_fluid_vars(
    loaded: &mut LoadedFluid,
    x: &[FourVector],
    k: &[FourVector],
    a: f64,
    f: &mut Fluid,
) {
    match (&mut loaded.state, f.model) {
        (ModelState::Numdisk(disk), model::NUMDISK) => disk.fluid_vars(x, k, a as f32, f),
        (ModelState::Thindisk(state), model::THINDISK) => {
            thindisk::get_thindisk_fluidvars(state, x, k, a as f32, f)
        }
        (ModelState::Ffjet(data), model::FFJET) => {
            let (rho, p, bmag, u, b) = ffjet::ffjet_vals(data, x, a as f32);
            f.rho = rho;
            f.p = p;
            f.bmag = bmag;
            f.u = u;
            f.b = b;
        }
        (ModelState::Sphacc, model::SPHACC) => {
            sphacc::get_sphacc_fluidvars(x, f);
        }
        (ModelState::Powerlaw(state), model::POWERLAW) => {
            powerlaw::get_powerlaw_fluidvars(state, x, a as f32, f);
        }
        (ModelState::HarmSeries(window), model::HARM) => window.fluid_vars(x, a as f32, f),
        (ModelState::Harmpi(window), _) => window.fluid_vars(x, a as f32, f),
        (ModelState::Thickdisk(window), _) => window.fluid_vars(x, a as f32, f),
        (ModelState::Mb09(window), _) => window.fluid_vars(x, a as f32, f),
        (ModelState::Iharm(window), _) => window.fluid_vars(x, a as f32, f),
        (ModelState::Koral(window), _) => window.fluid_vars(x, a as f32, f),
        (ModelState::Harm3dSeries(window), model::HARM3D) => window.fluid_vars(x, a as f32, f),
        (ModelState::Harm3d(data), model::HARM3D) => data.fluid_vars(x, a as f32, f),
        (ModelState::Harm(data), model::HARM) => {
            harm::get_harm_fluidvars(data, x, a as f32, f);
        }
        (ModelState::Sariaf(state), model::SARIAF) => {
            sariaf::get_sariaf_fluidvars(state, x, a as f32, f);
        }
        (ModelState::Phatdisk(state), model::PHATDISK) => {
            phatdisk::get_phatdisk_fluidvars(state, x, k, a as f32, f);
        }
        (ModelState::Hotspot(state), model::HOTSPOT) => {
            hotspot::get_hotspot_fluidvars(state, x, k, a, f);
        }
        (ModelState::Schnittman(state), model::SCHNITTMAN) => {
            schnittman::get_schnittman_hotspot_fluidvars(state, x, a, f);
        }
        (ModelState::Toy(state), model::TOY) => {
            toy::get_toy_fluidvars(state, x, a, f);
        }
        _ => {
            for v in f.u.iter_mut() {
                *v = FourVector::flat([0.0; 4]);
            }
            for v in f.b.iter_mut() {
                *v = FourVector::flat([0.0; 4]);
            }
        }
    }
}

/// Upstream `convert_fluid_vars` (array version): fluid -> cgs emission
/// quantities `(ncgs, ncgsnth, bcgs, tcgs)`.
pub fn convert_fluid_vars(
    f: &Fluid,
    sp: &SourceParams,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = f.npts;
    match f.model {
        model::THINDISK | model::NUMDISK => {
            // convert_fluidvars_thindisk: tcgs=f%rho, ncgs=1
            let tcgs: Vec<f64> = f.rho.iter().map(|v| *v as f64).collect();
            (vec![1.0; n], vec![0.0; n], vec![0.0; n], tcgs)
        }
        model::FFJET => {
            // convert_fluidvars_ffjet: ncgsnth=rho*nfac, bcgs=bmag*bfac
            let ncgsnth: Vec<f64> = f.rho.iter().map(|v| *v as f64 * sp.nfac).collect();
            let bcgs: Vec<f64> = f.bmag.iter().map(|v| *v as f64 * sp.bfac).collect();
            (vec![0.0; n], ncgsnth, bcgs, vec![0.0; n])
        }
        model::SPHACC => {
            // convert_fluidvars_sphacc: ncgs=rho, bcgs=bmag, tcgs=p
            let ncgs: Vec<f64> = f.rho.iter().map(|v| *v as f64).collect();
            let bcgs: Vec<f64> = f.bmag.iter().map(|v| *v as f64).collect();
            let tcgs: Vec<f64> = f.p.iter().map(|v| *v as f64).collect();
            (ncgs, vec![0.0; n], bcgs, tcgs)
        }
        model::SARIAF => {
            // convert_fluidvars_sariaf: ncgs=rho, bcgs=bmag, ncgsnth=rho2,
            // tcgs=p
            let ncgs: Vec<f64> = f.rho.iter().map(|v| *v as f64).collect();
            let bcgs: Vec<f64> = f.bmag.iter().map(|v| *v as f64).collect();
            let ncgsnth: Vec<f64> = f.rho2.iter().map(|v| *v as f64).collect();
            let tcgs: Vec<f64> = f.p.iter().map(|v| *v as f64).collect();
            (ncgs, ncgsnth, bcgs, tcgs)
        }
        model::HOTSPOT => {
            let (ncgs, ncgsnth, bcgs, tcgs) = hotspot::convert_hotspot(f);
            (ncgs, ncgsnth, bcgs, tcgs)
        }
        model::SCHNITTMAN => {
            let (ncgs, ncgsnth, bcgs, tcgs) = schnittman::convert_schnittman(f);
            (ncgs, ncgsnth, bcgs, tcgs)
        }
        model::TOY => {
            let (ncgs, ncgsnth, bcgs, tcgs) = toy::convert_toy(f);
            (ncgs, ncgsnth, bcgs, tcgs)
        }
        model::KORAL
        | model::KORALNTH
        | model::KORAL3D
        | model::KORAL3D_DISK
        | model::KORAL3D_TOPJET
        | model::KORAL3D_BOTJET => koral::convert(f, sp),
        model::THICKDISK => thickdisk::convert(f, sp),
        model::MB09 => mb09::convert(f, sp),
        model::HARM3D | model::IHARM | model::HARMPI => harm3d::convert(f, sp),
        model::HARM => {
            // convert_fluidvars_harm: scale_sim_units + monika_e with
            // rlow=muval, rhigh=muval/gminval; T_e = T_p * trat
            // The original assigns a default REAL literal to double-precision mdot.
            let (ncgs, bcgs, tempcgs) =
                harm::scale_sim_units(sp.mbh, sp.mdot, f64::from(0.003_f32), &f.rho, &f.p, &f.bmag);
            let trat = powerlaw::monika_e(&f.rho, &f.p, &f.bmag, sp.muval, sp.muval / sp.gminval);
            let tcgs: Vec<f64> = (0..n).map(|i| tempcgs[i] * trat[i]).collect();
            (ncgs.clone(), ncgs, bcgs, tcgs)
        }
        model::POWERLAW => {
            // convert_fluidvars_powerlaw
            let ncgs: Vec<f64> = f.rho.iter().map(|v| *v as f64).collect();
            let bcgs: Vec<f64> = f.bmag.iter().map(|v| *v as f64).collect();
            let ncgsnth: Vec<f64> = f.rho2.iter().map(|v| *v as f64).collect();
            let rlow = 1.0 / sp.muval - 1.0;
            let rhigh = sp.gminval * (1.0 / sp.muval - 1.0);
            // convert_fluidvars_powerlaw passes rho as both arguments to the
            // native heating routine. The stored temperature enters only below.
            let trat = powerlaw::monika_e(&f.rho, &f.rho, &f.bmag, rlow, rhigh);
            let tcgs: Vec<f64> = (0..n).map(|i| f.p[i] as f64 / (1.0 + trat[i])).collect();
            (ncgs, ncgsnth, bcgs, tcgs)
        }
        _ => (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]),
    }
}

/// Upstream `assign_source_params` for `stype='const'`: constant gmin/mu/
/// jetalpha per point.
pub fn assign_source_params(sp: &mut SourceParams) {
    // CONST case (upstream select case(sp%type) case (CONST))
    sp.gmin = vec![sp.gminval; sp.gmin.len().max(1)];
    sp.jetalpha = vec![sp.jetalphaval; sp.jetalpha.len().max(1)];
    sp.mu = vec![sp.muval; sp.mu.len().max(1)];
}
