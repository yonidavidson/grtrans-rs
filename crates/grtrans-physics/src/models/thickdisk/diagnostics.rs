//! Single-dump radial profiles and azimuthally integrated THICKDISK diagnostics.
use super::{file, path, Geometry, Header, Snapshot};
use grtrans_core::{
    four_vector::FourVector,
    kerr::{angular_cell_weight, blmetric_cov},
};
use std::{collections::BTreeMap, f64::consts::PI};

#[derive(Default, Debug)]
pub struct Diagnostics {
    pub radial: BTreeMap<&'static str, Vec<f64>>,
    /// Row-major [radius, polar angle].
    pub polar: BTreeMap<&'static str, Vec<Vec<f64>>>,
}
struct Cell {
    rho: f64,
    p: f64,
    r: f64,
    theta: f64,
    u: [f64; 4],
    b: [f64; 4],
    uc: [f64; 4],
    bc: [f64; 4],
    b2: f64,
    jet: f64,
    wind: f64,
}
impl Cell {
    fn new(row: [f32; 10], r: f64, theta: f64, spin: f64, magnetic: bool) -> Self {
        let c = row.map(f64::from);
        let metric = blmetric_cov(r, theta, spin);
        let u = FourVector::new([c[9], c[2], c[3], c[4]], metric);
        let b = FourVector::new([c[5], c[6], c[7], c[8]], metric);
        let b2 = b.norm_sq();
        let uc = u.lower();
        let (rho, p) = (c[0], c[1]);
        let (jet, wind) = if magnetic {
            let sigma = b2 / rho;
            (sigma >= 1., sigma < 1. && p / (b2 / 2.) < 2.)
        } else {
            let h = uc[0] * (4. * p + rho) / rho;
            let out = uc[0] * u.data[1] < 0.;
            (
                out && h < f64::from(-1.3_f32),
                out && h < -1. && h >= f64::from(-1.3_f32),
            )
        };
        Self {
            rho,
            p,
            r,
            theta,
            u: u.data,
            b: b.data,
            uc,
            bc: b.lower(),
            b2,
            jet: u8::from(jet) as f64,
            wind: u8::from(wind) as f64,
        }
    }
    fn out(&self) -> f64 {
        self.jet + self.wind
    }
    fn velocity(&self) -> f64 {
        self.u[1] / self.u[0]
    }
    fn mass_flux(&self) -> f64 {
        self.rho * self.u[1]
    }
    fn em(&self, q: usize) -> f64 {
        self.b2 * self.uc[0] * self.u[q] - self.bc[0] * self.b[q]
    }
    fn thermal(&self, q: usize) -> f64 {
        4. * self.p * self.uc[0] * self.u[q]
    }
    fn kinetic(&self) -> f64 {
        (self.uc[0] + 1.) * self.u[1] * self.rho
    }
    fn total(&self, q: usize) -> f64 {
        self.rho * self.uc[0] * self.u[q] + self.thermal(q) + self.em(q)
    }
}

struct Shell {
    cells: Vec<Cell>,
    weights: Vec<f64>,
    nz: usize,
    ny: usize,
}
impl Shell {
    fn sum(&self, field: impl Fn(&Cell) -> f64) -> f64 {
        self.cells
            .iter()
            .zip(&self.weights)
            .map(|(c, w)| field(c) * w)
            .sum()
    }
    fn azimuth(&self, field: impl Fn(&Cell) -> f64) -> Vec<f64> {
        self.cells
            .chunks_exact(self.nz)
            .zip(self.weights.chunks_exact(self.nz))
            .map(|(row, weights)| {
                row.iter()
                    .zip(weights)
                    .map(|(c, w)| field(c) * w)
                    .sum::<f64>()
                    * self.ny as f64
            })
            .collect()
    }
    fn thickness(&self) -> f64 {
        let mut total = 0.;
        for k in 0..self.nz {
            let values = self
                .cells
                .iter()
                .zip(&self.weights)
                .skip(k)
                .step_by(self.nz);
            let mass = values.clone().map(|(c, w)| c.rho * w).sum::<f64>();
            let mean = PI / 2.
                + values
                    .clone()
                    .map(|(c, w)| c.rho * (c.theta - PI / 2.) * w)
                    .sum::<f64>()
                    / mass;
            let variance = values
                .map(|(c, w)| c.rho * (c.theta - mean).powi(2) * w)
                .sum::<f64>()
                / mass;
            total += variance.sqrt();
        }
        total / self.nz as f64
    }
    fn append(&self, result: &mut Diagnostics) {
        let mass = self.sum(|c| c.rho);
        let omega = self.sum(|c| c.rho * c.u[3] / c.u[0]) / mass;
        let alfven =
            self.sum(|c| c.rho * (c.b[2] * c.bc[2] / (c.b2 + c.rho + 4. * c.p)).sqrt()) / mass;
        let wavelength = 2. * PI * (alfven / omega).abs();
        let thickness = self.thickness();
        let profiles = [
            (
                "mdot",
                self.sum(|c| f64::from(-(c.rho as f32) * (c.u[1] as f32))),
            ),
            ("jet_power", self.sum(|c| c.em(1) * c.jet)),
            ("wind_power", self.sum(|c| c.em(1) * c.wind)),
            ("therm", self.sum(|c| c.thermal(1) * c.out())),
            ("kinetic", self.sum(|c| c.kinetic() * c.out())),
            ("jet_magenergy", self.sum(|c| 0.5 * c.b2 * c.out())),
            (
                "jet_vel",
                self.sum(|c| c.velocity() * c.out()) / self.sum(Cell::out),
            ),
            ("jetmom", self.sum(|c| c.mass_flux() * c.out())),
            ("jet_totpower", self.sum(|c| c.total(1) * c.out())),
            ("wind_therm", self.sum(|c| c.thermal(1) * c.wind)),
            ("wind_kinetic", self.sum(|c| c.kinetic() * c.wind)),
            ("vr", self.sum(|c| c.rho * c.velocity()) / mass),
            ("ur", self.sum(Cell::mass_flux) / mass),
            (
                "smri",
                self.sum(|c| c.rho * 2. * c.r / wavelength * thickness) / mass,
            ),
            ("pmag", self.sum(|c| c.rho * c.b2 / 2.) / mass),
            ("pmagnowt", self.sum(|c| c.b2 / 2.)),
            ("pgas", self.sum(|c| c.rho * c.p) / mass),
            ("pgasnowt", self.sum(|c| c.p)),
            ("beta", self.sum(|c| c.rho * c.p / (c.b2 / 2.)) / mass),
            ("thetad", thickness),
            ("bz", self.sum(|c| c.rho * c.b[2]) / mass),
            ("rhoint", mass),
            ("vr2", self.sum(|c| c.rho * c.velocity().powi(2)) / mass),
            (
                "alphamag",
                self.sum(|c| {
                    f64::from(c.rho as f32 / 2. / c.p as f32)
                        * (c.u[1] * c.u[3] * c.b2 - c.b[1] * c.b[3])
                }) / mass,
            ),
            ("omega", omega),
            ("bzcov", self.sum(|c| c.rho * c.bc[2]) / mass),
            ("bphi", self.sum(|c| c.rho * c.b[3]) / mass),
            ("bphicov", self.sum(|c| c.rho * c.bc[3]) / mass),
        ];
        for (name, value) in profiles {
            result.radial.entry(name).or_default().push(value);
        }
        let maps = [
            (
                "gaminf_az",
                self.azimuth(|c| -c.total(1) / c.mass_flux() * c.out()),
            ),
            ("jetpower2d", self.azimuth(|c| c.em(1))),
            ("therm2d", self.azimuth(|c| c.thermal(1))),
            ("thermout2d", self.azimuth(|c| c.thermal(1) * c.out())),
            ("jetvel2d", self.azimuth(Cell::velocity)),
            ("jetmom2d", self.azimuth(Cell::mass_flux)),
            ("totpower2d", self.azimuth(|c| c.total(1))),
            ("jetpower2dth", self.azimuth(|c| c.em(2))),
            ("therm2dth", self.azimuth(|c| c.thermal(2))),
            ("thermout2dth", self.azimuth(|c| c.thermal(2) * c.jet)),
            ("totpower2dth", self.azimuth(|c| c.total(2))),
            ("pgas2d", self.azimuth(|c| c.p)),
            ("pmag2d", self.azimuth(|c| c.b2 / 2.)),
        ];
        for (name, row) in maps {
            result.polar.entry(name).or_default().push(row);
        }
    }
}

/// Compute the upstream diagnostics using the raw BL four-velocity before the camera's LNRF conversion.
pub fn profiles(
    grid_path: &str,
    prefix: &str,
    index: i32,
    spin: f64,
    jonfix: bool,
    magnetic: bool,
) -> Result<Diagnostics, String> {
    let data = file(&path(prefix, index))?;
    let (h, _) = Header::parse(&data)?;
    let geo = Geometry::read(grid_path, &h)?;
    let snap = Snapshot::decode(&data, &geo, spin, jonfix, false)?;
    let [nx, ny, nz] = h.dims;
    let dphi = geo.point(nx * ny).4 - geo.point(0).4;
    let mut result = Diagnostics::default();
    for ix in 0..nx {
        let mut cells = Vec::with_capacity(ny * nz);
        let mut angles = Vec::with_capacity(ny * nz);
        for iy in 0..ny {
            for iz in 0..nz {
                let i = (iz * ny + iy) * nx + ix;
                let (_, _, r, theta, _) = geo.point(i);
                cells.push(Cell::new(snap.cells[i], r, theta, spin, magnetic));
                angles.push(theta);
            }
        }
        let weights = cells
            .iter()
            .enumerate()
            .map(|(i, c)| angular_cell_weight(c.r, &angles, spin, dphi, i, (ny, nz)))
            .collect();
        Shell {
            cells,
            weights,
            nz,
            ny,
        }
        .append(&mut result);
    }
    Ok(result)
}
