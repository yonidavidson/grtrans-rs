//! Shared spatial grid and trilinear interpolation in MB09 and THICKDISK.
pub(super) mod coordinates;
use super::records::{invalid, Records};
use crate::fluid::Fluid;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{bl2ks_phi, blmetric_cov_f32, lnrf_frame_inv_f32};
use grtrans_core::math::zbrent;
use std::{f64::consts::TAU, fs, io};
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Map {
    Mb09,
    Thickdisk(f64),
}
impl Map {
    pub(super) fn radial_break(self) -> f64 {
        match self {
            Self::Mb09 => 25.,
            Self::Thickdisk(x) => x,
        }
    }
    fn log_radius(self, x: f64) -> f64 {
        coordinates::log_radius(x, self.radial_break())
    }
    pub fn radius(self, x: f64) -> f64 {
        self.log_radius(x).exp()
    }
    fn theta(self, x: f64, r: f64) -> f64 {
        match self {
            Self::Mb09 => super::mb09::theta(x, r),
            Self::Thickdisk(_) => super::thickdisk::coordinates::theta(x, r),
        }
    }
    fn grid_coordinates(self, r: f32, th: f32, ph: f32) -> [f32; 3] {
        let original = match self {
            Self::Thickdisk(xbr) => super::thickdisk::coordinates::grid_coordinates(r, th, ph, xbr),
            Self::Mb09 => {
                super::mb09::coordinates::grid_coordinates(r, th, ph, self.radial_break())
            }
        };
        if let Some(point) = original {
            return point;
        }
        // Keep supporting simulation grids extending beyond the native radial root bracket.
        let r = f64::from(r);
        let radial_break = self.radial_break();
        let log_r = r.ln();
        let x = if log_r <= radial_break {
            log_r
        } else {
            zbrent(|x| log_r - self.log_radius(x), radial_break, log_r, 1e-6)
        };
        let target = f64::from(th);
        let y = if target <= self.theta(0., r) {
            0.
        } else if target >= self.theta(1., r) {
            1.
        } else {
            zbrent(|y| target - self.theta(y, r), 0., 1., 1e-6)
        };
        [x as f32, y as f32, (f64::from(ph) / TAU) as f32]
    }
}

/// Full MB09-format grid, in the x1-fastest order used by both Fortran readers.
#[derive(Debug)]
pub struct CoordinateGrid {
    pub dimensions: [usize; 3],
    /// x1, x2 and x3 at every cell, including nonseparable grids.
    pub coordinates: [Vec<f64>; 3],
}

// Borrow ordinary records. Assemble a buffer only for a split logical record.
pub(super) struct CoordinateRecords<'a> {
    records: Records<'a>,
    dimensions: [usize; 3],
    cells: usize,
    components: [std::borrow::Cow<'a, [u8]>; 3],
}

impl<'a> CoordinateRecords<'a> {
    pub(super) fn read(bytes: &'a [u8]) -> io::Result<Self> {
        Records::detect(bytes, Self::decode)
    }

    fn decode(mut records: Records<'a>) -> io::Result<Self> {
        let header = records.logical_prefix(12)?;
        let words = header.as_chunks::<4>().0;
        let dimensions = std::array::from_fn(|i| records.u32(words[i]) as usize);
        if dimensions.iter().any(|&n| n > i32::MAX as usize) {
            return Err(invalid("invalid simulation grid dimensions"));
        }
        let cells = dimensions
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or_else(|| invalid("grid size overflow"))?;
        let length = cells
            .checked_mul(8)
            .ok_or_else(|| invalid("grid size overflow"))?;
        let components = [
            records.logical_prefix(length)?,
            records.logical_prefix(length)?,
            records.logical_prefix(length)?,
        ];
        Ok(Self {
            records,
            dimensions,
            cells,
            components,
        })
    }
}

impl CoordinateGrid {
    /// Read a sequential grid with four-byte record markers in either byte order.
    /// Each logical coordinate record contains one double per cell. Fortran
    /// discards any remaining values at the end of that logical record.
    pub fn read(bytes: &[u8]) -> io::Result<Self> {
        let input = CoordinateRecords::read(bytes)?;
        Ok(Self {
            dimensions: input.dimensions,
            coordinates: input.components.map(|part| {
                part.as_chunks::<8>()
                    .0
                    .iter()
                    .map(|&w| input.records.f64(w))
                    .collect()
            }),
        })
    }
}

#[derive(Debug)]
pub(super) struct Grid {
    map: Map,
    pub axes: [Vec<f64>; 3],
    pub radii: Vec<f64>,
    pub cells: usize,
}
impl Grid {
    pub fn read(path: &str, map: Map) -> io::Result<Self> {
        Self::from_coordinates(CoordinateRecords::read(&fs::read(path)?)?, map)
    }
    pub(super) fn from_coordinates(input: CoordinateRecords<'_>, map: Map) -> io::Result<Self> {
        let CoordinateRecords {
            records,
            dimensions: dims,
            cells,
            components,
        } = input;
        if dims.iter().any(|&n| n < 2) {
            return Err(invalid("grid needs at least two cells per axis"));
        }
        let mut axes = [Vec::new(), Vec::new(), Vec::new()];
        for (axis, stride) in [1, dims[0], dims[0] * dims[1]].into_iter().enumerate() {
            let words = components[axis].as_chunks::<8>().0;
            let values: Vec<_> = (0..dims[axis])
                .map(|i| records.f64(words[i * stride]))
                .collect();
            if !values.iter().all(|x| x.is_finite()) || values.windows(2).any(|p| p[1] <= p[0]) {
                return Err(invalid("simulation grid axes must increase"));
            }
            if words
                .iter()
                .enumerate()
                .any(|(i, &w)| records.f64(w) != values[(i / stride) % dims[axis]])
            {
                return Err(invalid(
                    "simulation grid must be separable in modified Kerr–Schild coordinates",
                ));
            }
            axes[axis] = values;
        }
        let radii = axes[0].iter().copied().map(|x| map.radius(x)).collect();
        Ok(Self {
            axes,
            radii,
            cells,
            map,
        })
    }
}

impl Grid {
    pub fn from_axes(axes: [Vec<f64>; 3], cells: usize, map: Map) -> io::Result<Self> {
        if axes.iter().any(|v| {
            v.len() < 2 || !v.iter().all(|x| x.is_finite()) || v.windows(2).any(|p| p[1] <= p[0])
        }) {
            return Err(invalid("simulation grid axes must increase"));
        }
        let radii = axes[0].iter().map(|&x| map.radius(x)).collect();
        Ok(Self {
            axes,
            radii,
            cells,
            map,
        })
    }
    pub fn assign(&self, cells: &[[f32; 10]], point: &FourVector, a: f32, f: &mut Fluid, i: usize) {
        let [_, r, th, ph] = point.data.map(|v| v as f32);
        let r64 = f64::from(r);
        let grid = self;
        let theta = |x, r| self.map.theta(x, r);
        let mut fields = [0., 1., 0., 1., 0., 1., 1., 1., 1., 1.];
        if r64 > grid.radii[0] && r64 <= *grid.radii.last().unwrap() {
            let axis_index = |axis: &[f64], x: f64| {
                ((x - axis[0]) / (axis[axis.len() - 1] - axis[0]) * (axis.len() - 1) as f64).floor()
                    as isize
            };
            let [xs, ys, zs] = &grid.axes;
            let ph = (bl2ks_phi(r64, f64::from(ph), f64::from(a)) as f32)
                .rem_euclid(std::f32::consts::TAU);
            let [x, y, z_coord] = self.map.grid_coordinates(r, th, ph);
            let ix = axis_index(xs, f64::from(x)).clamp(0, xs.len() as isize - 2) as usize;
            let iy = axis_index(ys, f64::from(y));
            let lower = iy.clamp(0, ys.len() as isize - 1) as usize;
            let upper = (iy + 1).clamp(0, ys.len() as isize - 1) as usize;
            let iz = axis_index(zs, f64::from(z_coord));
            let (z, next_z, wrap) = match self.map {
                Map::Mb09 => {
                    let z = iz.rem_euclid(zs.len() as isize) as usize;
                    (z, (z + 1) % zs.len(), iz < 0)
                }
                Map::Thickdisk(_) => {
                    let clamp = |v: isize| v.clamp(0, zs.len() as isize - 1) as usize;
                    (clamp(iz), clamp(iz + 1), false)
                }
            };
            let dz = (TAU * (zs[1] - zs[0])) as f32;
            let min_phi = (zs[z] * TAU - if wrap { TAU } else { 0. }) as f32;
            let wp = (ph - min_phi) / dz;
            let wt = if lower == upper {
                0.
            } else {
                ((f64::from(th) - theta(ys[lower], r64)).abs()
                    / f64::from((theta(ys[upper], r64) - theta(ys[lower], r64)) as f32))
                    as f32
            };
            let wr = if grid.radii[ix] <= f64::from(1. + (1. - a * a).sqrt()) {
                1.
            } else {
                ((r64 - grid.radii[ix]) / (grid.radii[ix + 1] - grid.radii[ix])) as f32
            };
            for (k, v) in fields.iter_mut().enumerate() {
                let cell =
                    |x: usize, y: usize, z: usize| cells[(z * ys.len() + y) * xs.len() + x][k];
                let plane = |z| {
                    let polar = |x| cell(x, lower, z) * (1. - wt) + cell(x, upper, z) * wt;
                    polar(ix) * (1. - wr) + polar(ix + 1) * wr
                };
                *v = plane(z) * (1. - wp) + plane(next_z) * wp;
            }
        }
        f.rho[i] = fields[0];
        f.p[i] = fields[1];
        let metric = blmetric_cov_f32(r, th, a);
        f.b[i] = FourVector::new(
            [fields[5], fields[6], fields[7], fields[8]].map(f64::from),
            metric,
        );
        f.bmag[i] = (f.b[i].norm_sq() as f32).max(0.).sqrt();
        let (vr, vt, vp) = lnrf_frame_inv_f32(fields[2], fields[3], fields[4], r, a, th);
        let ut = f64::from(fields[9]);
        f.u[i] = FourVector::new(
            [
                ut,
                ut * f64::from(vr),
                ut * f64::from(vt),
                ut * f64::from(vp),
            ],
            metric,
        );
    }
}
