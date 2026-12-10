//! Radial stretching and disk/jet polar coordinates of HARMPI (BL=3).
use grtrans_core::math::zbrent;
use std::f64::consts::{FRAC_PI_2, PI};

const SMALL: f64 = 1e-20_f32 as f64;

#[derive(Clone, Debug)]
struct Region {
    start: f64,
    end: f64,
    inner_power: f64,
    outer_power: f64,
}
#[derive(Clone, Debug)]
/// Disk and jet coordinate map from an extended HARMPI BL3 simulation header.
#[doc(alias = "transformbl2mksbl3")]
pub struct Bl3Coordinates {
    offset: f64,
    xbreak: f64,
    power: f64,
    stretch: f64,
    start: f64,
    x10: f64,
    x20: f64,
    frac_disk: f64,
    frac_jet: f64,
    scale: f64,
    disk: Region,
    jet: Region,
}
fn transition(x: f64) -> f64 {
    if x <= 0. {
        0.
    } else if x >= 1. {
        1.
    } else {
        let a = PI * (x - 0.5);
        (64. + (5. * PI * x).cos() + 70. * a.sin() + 5. * (3. * a).sin()) / 128.
    }
}
fn transition_between(x: f64, xa: f64, xb: f64, ya: f64, yb: f64) -> f64 {
    ya + (yb - ya) * transition((x - xa) / (xb - xa))
}
fn angle(x: f64) -> f64 {
    if (-1. ..1.).contains(&x) {
        let a = FRAC_PI_2 * (1. + x);
        (1. + x
            + (-140. * a.sin() + 10. * (3. * a).sin() / 3. + 2. * (5. * a).sin() / 5.) / (64. * PI))
            * 0.5
    } else if x > 1. {
        x
    } else {
        0.
    }
}
fn limited_line(x: f64, center: f64, width: f64, level: f64) -> f64 {
    level - width * angle((center - x) / width)
}
fn smooth_min(x: f64, y: f64, width: f64) -> f64 {
    limited_line(x, y, width, y)
}
fn smooth_max(x: f64, y: f64, width: f64) -> f64 {
    -smooth_min(-x, -y, width)
}
impl Region {
    fn theta(&self, y: f64, r: f64, scale: f64) -> f64 {
        let r1 = smooth_min(r / self.start, 1., 0.5) * (self.start / scale);
        let limit = self.end / self.start;
        let r2 = smooth_min(r / (r1 * scale), limit, 0.5 * limit);
        let nu = r1.powf(0.5 * self.inner_power) * r2.powf(0.5 * self.outer_power);
        polar_angle(y, nu)
    }
}
fn polar_angle(y: f64, nu: f64) -> f64 {
    if y > 0.5 {
        PI + (((y - 1.) * FRAC_PI_2).tan() / nu).atan()
    } else {
        FRAC_PI_2 + ((y * FRAC_PI_2).tan() * nu).atan()
    }
}
fn fold_quadrant(y: f64) -> (f64, bool) {
    let mut folded = y - 4. * ((y + 2.) / 4.).floor();
    let mut mirrored = folded > 0.;
    if mirrored {
        folded = -folded;
    }
    if folded < -1. {
        folded = -2. - folded;
        mirrored = !mirrored;
    }
    (folded, mirrored)
}
fn smooth_extremum(x: f64, y: f64, width: f64, direction: f64) -> f64 {
    if direction > 0. {
        smooth_max(x, y, width)
    } else {
        smooth_min(x, y, width)
    }
}
/// Geometry initialized by the standalone Fortran `read_bl3_vars` routine.
/// Simulation readers take their geometry from the dump header.
impl Default for Bl3Coordinates {
    fn default() -> Self {
        // Upstream evaluates Rin and the jet fraction in default REAL.
        let rin = f64::from(0.87_f32 * (1. + (1. - 0.5_f32.powi(2)).sqrt()));
        Self {
            offset: 0.,
            xbreak: 400_f64.ln(),
            power: 4.,
            stretch: 1.,
            start: rin.ln(),
            x10: 5.,
            x20: -1. + 1. / 256.,
            frac_disk: 0.25,
            frac_jet: f64::from(0.4_f32),
            scale: rin,
            disk: Region {
                start: 2. * rin,
                end: 5. * rin,
                inner_power: -2.,
                outer_power: 0.75,
            },
            jet: Region {
                start: 2. * rin,
                end: 1000.,
                inner_power: -2.,
                outer_power: 0.75,
            },
        }
    }
}
impl Bl3Coordinates {
    pub(super) fn from_header(h: &[f64]) -> Result<Self, String> {
        // The 46-word header omits the disk/jet geometry. The active Fortran
        // reader leaves those variables unset, so it cannot identify this map.
        if h.len() < 61 {
            return Err("HARMPI BL3 requires the extended disk and jet geometry header".into());
        }
        let extra = |i: usize| h.get(i).copied().unwrap_or_default();
        if h[46] <= h[36]
            || h[47] <= 0.
            || h[48] < 0.
            || h[51] < 0.
            || h[52] < 0.
            || h[51] + h[52] >= 1.
            || [53, 54, 55, 56, 59].iter().any(|&i| h[i] <= 0.)
        {
            return Err("invalid HARMPI BL3 geometry parameters".into());
        }
        Ok(Self {
            offset: h[36],
            xbreak: (h[46] - h[36]).ln(),
            power: h[47],
            stretch: h[48],
            start: h[10],
            x10: h[49],
            x20: h[50],
            frac_disk: h[51],
            frac_jet: h[52],
            scale: h[59],
            disk: Region {
                start: h[53],
                end: h[54],
                inner_power: extra(63),
                outer_power: extra(64),
            },
            jet: Region {
                start: h[55],
                end: h[56],
                inner_power: extra(62),
                outer_power: h[57],
            },
        })
    }
    fn log_radius(&self, x: f64) -> f64 {
        x + self.stretch * (x - self.xbreak).max(0.).powf(self.power)
    }
    /// Physical radius at computational x1, including stretching above the breakpoint.
    pub fn radius(&self, x: f64) -> f64 {
        self.offset + self.log_radius(x).exp()
    }
    /// Target radius minus the mapped radius (findx1mks).
    pub fn radial_residual(&self, x: f64, target: f64) -> f64 {
        target - self.radius(x)
    }
    fn native_radial_coordinate(&self, r: f64) -> Option<f64> {
        (r.is_finite() && r >= self.radius(0.) && r <= self.radius(10.))
            .then(|| zbrent(|x| self.radial_residual(x, r), 0., 10., 1e-6))
    }
    pub(super) fn radial_coordinate(&self, r: f64) -> f64 {
        if let Some(x) = self.native_radial_coordinate(r) {
            return x;
        }
        // The camera can encounter rays outside the standalone Fortran bracket.
        let target = (r - self.offset).ln();
        if target <= self.xbreak {
            target
        } else {
            zbrent(|x| target - self.log_radius(x), self.xbreak, target, 1e-6)
        }
    }
    /// Physical polar angle of the original disk/jet map before cylindrification.
    pub fn theta(&self, y: f64, r: f64) -> f64 {
        let w = transition_between(y.abs(), self.frac_disk, 1. - self.frac_jet, 0., 1.);
        w * self.jet.theta(y, r, self.scale) + (1. - w) * self.disk.theta(y, r, self.scale)
    }
    /// Target polar angle minus the disk/jet map used by the BL3 camera inverse.
    pub fn polar_residual(&self, y: f64, r: f64, target: f64) -> f64 {
        target - self.theta(y, r)
    }
    pub(super) fn polar_coordinate(&self, target: f64, r: f64) -> f64 {
        if target <= self.theta(-1., r) {
            return -1.;
        }
        if target >= self.theta(1., r) {
            return 1.;
        }
        zbrent(|y| self.polar_residual(y, r, target), -1., 1., 1e-6)
    }
    /// Invert physical coordinates on the upstream brackets, x1 in [0,10] and
    /// x2 in [−1,1]. Azimuth stays in radians. Outside the domain, return None.
    pub fn grid_coordinates(&self, r: f32, theta: f32, phi: f32) -> Option<[f32; 3]> {
        if !(0. ..=std::f32::consts::PI).contains(&theta) || !phi.is_finite() {
            return None;
        }
        let r = f64::from(r);
        Some([
            self.native_radial_coordinate(r)? as f32,
            self.polar_coordinate(f64::from(theta), r) as f32,
            phi,
        ])
    }
    fn scaled_polar_sine(&self, y: f64, r0: f64, r: f64) -> f64 {
        r0 * self.theta(y, r0).sin() / r
    }
    fn inner_angle(&self, y: f64, r: f64, theta_c: f64, theta_mid: f64, theta0: f64) -> f64 {
        (self.theta(y, r) - theta_c) / (theta_mid - theta_c) * (theta_mid - theta0) + theta0
    }
    fn cylindrical_sine(&self, r: f64, y: f64, r0: f64) -> f64 {
        let theta_mid = self.theta(0., r);
        let theta_c = self.theta(self.x20, r);
        let theta0 = self.scaled_polar_sine(self.x20, r0, r).asin();
        let sines = |x| {
            (
                self.scaled_polar_sine(x, r0, r),
                self.inner_angle(x, r, theta_c, theta_mid, theta0).sin(),
            )
        };
        let (a1, a2) = sines(-1.);
        let width = (a2 - a1).abs() + SMALL;
        let (s1, s2) = sines(y);
        smooth_extremum(s1, s2, width, r - r0)
    }
    /// Polar angle after the near-axis cylindrification used for vector derivatives.
    pub fn cylindrical_theta(&self, y: f64, r: f64) -> f64 {
        let (folded, mirrored) = fold_quadrant(y);
        let r0 = self.radius(self.x10);
        let rt = self.radius(((self.x10.exp() + self.start.exp()) * 0.5).ln());
        let width = rt
            * (self.cylindrical_sine(rt, folded, r0) - self.theta(folded, rt).sin()).abs()
            + SMALL;
        let original = self.theta(folded, r);
        let sine = smooth_max(
            r * original.sin(),
            r * self.cylindrical_sine(r, folded, r0),
            width,
        ) / r;
        let correction = sine.clamp(-1., 1.).asin() - original;
        self.theta(y, r) + if mirrored { -correction } else { correction }
    }
    /// Full dumps use the numerical derivatives of the cylindrified map.
    pub fn derivatives(&self, x: f64, y: f64) -> [f64; 3] {
        let r = self.radius(x);
        let dx = if x == 0. { 1e-4 } else { 1e-4 * x };
        let dy = if y == 0. { 1e-6 } else { 1e-6 * y };
        let lo = self.radius(x - 0.5 * dx);
        let hi = self.radius(x + 0.5 * dx);
        [
            (hi - lo) / dx,
            (self.cylindrical_theta(y, hi) - self.cylindrical_theta(y, lo)) / dx,
            (self.cylindrical_theta(y + 0.5 * dy, r) - self.cylindrical_theta(y - 0.5 * dy, r))
                / dy,
        ]
    }
}

impl super::DumpHeader {
    /// Construct the BL3 map for an extended BL3 header. Other coordinate
    /// systems return None. A BL3 header missing the geometry returns an error.
    pub fn bl3_coordinates(&self) -> Result<Option<Bl3Coordinates>, String> {
        (self.coordinate_system == Some(3.))
            .then(|| Bl3Coordinates::from_header(&self.fields))
            .transpose()
    }
}

pub(super) fn transform_vector(v: [f64; 4], derivatives: [f64; 3]) -> [f64; 4] {
    let [dr, tx, ty] = derivatives;
    [v[0], dr * v[1], tx * v[1] + ty * v[2], v[3]]
}

impl Bl3Coordinates {
    /// Convert contravariant grid components to spherical Kerr–Schild components.
    /// Compact dumps supply a geometry point. Full dumps differentiate the map.
    pub fn grid_vector_to_ks(
        &self,
        v: [f64; 4],
        x: f64,
        y: f64,
        grid: Option<&super::GridPoint>,
    ) -> [f64; 4] {
        let derivatives = grid.map_or_else(
            || self.derivatives(x, y),
            super::GridPoint::vector_derivatives,
        );
        transform_vector(v, derivatives)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn bl3_geometry_kernels_match_fortran() {
        let m = Bl3Coordinates::default();
        let r0 = m.radius(m.x10);
        let mut worst = [0f64; 2];
        let mut exact = 0;
        let mut count = 0;
        for line in
            include_str!("../../../../../reference/fixtures/fortran/harmpi_bl3_kernels.txt").lines()
        {
            let row: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let [x, y, width, level, dir, nu, r, expected @ ..] = row.as_slice() else {
                panic!("short row")
            };
            let (x, y, width, level, dir, nu, r) = (*x, *y, *width, *level, *dir, *nu, *r);
            let (folded, mirrored) = fold_quadrant(x);
            let sine0 = m.scaled_polar_sine(m.x20, r0, r);
            let actual = [
                transition(x),
                transition_between(x, -0.5, 0.5, 2., -3.),
                angle(x),
                limited_line(x, 0.5, 0.25, -0.75),
                limited_line(x, y, width, level),
                smooth_min(x, y, width),
                smooth_min(x, 0.5, 0.25),
                smooth_max(x, y, width),
                smooth_extremum(x, y, width, dir),
                folded,
                f64::from(mirrored),
                polar_angle(x, nu),
                m.theta(folded, r).sin(),
                sine0,
                m.inner_angle(folded, r, m.theta(m.x20, r), m.theta(0., r), sine0.asin()),
                m.scaled_polar_sine(folded, r0, r),
                m.cylindrical_sine(r, folded, r0),
                m.theta(x, r),
                m.cylindrical_theta(x, r),
                m.radius(r.ln()),
                r0,
                m.x20,
            ];
            assert_eq!(actual.len(), expected.len());
            for (column, (got, want)) in actual.into_iter().zip(expected).enumerate() {
                let error = (got - want).abs() / want.abs().max(1.);
                assert!(
                    error < if column == 18 { 3e-8 } else { 2e-12 },
                    "x={x} column {column}: {got} vs {want}"
                );
                let group = usize::from(column == 18);
                worst[group] = worst[group].max(error);
                exact += usize::from(got == *want);
                count += 1;
            }
        }
        assert_eq!(count, 462);
        eprintln!("BL3 component checks {exact}/{count} exact, maximum scaled errors (other, cylindrified angle) {worst:?}");
    }
    #[test]
    fn stretched_grid_and_jacobian_match_fortran() {
        let mut h = [0.; 70];
        h[10] = (2.55_f64 - 0.2).ln();
        h[36] = 0.2;
        h[46..61].copy_from_slice(&[
            24.,
            3.,
            0.12,
            1.5_f64.ln(),
            -0.96,
            0.25,
            0.4,
            5.,
            22.,
            6.,
            120.,
            0.8,
            0.,
            2.55,
            3.,
        ]);
        h[62..65].copy_from_slice(&[-1.4, -1.1, 0.6]);
        let map = Bl3Coordinates::from_header(&h).unwrap();
        for line in
            include_str!("../../../../../reference/fixtures/fortran/test_harmpi_bl3_grid.txt")
                .lines()
        {
            let row: Vec<f64> = line
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            let [x, y, r, theta, dr, tx, ty]: [f64; 7] = row.try_into().unwrap();
            assert!((map.radius(x) - r).abs() < 1e-10);
            assert!((map.radial_coordinate(r) - x).abs() < 1e-6);
            assert!((map.cylindrical_theta(y, r) - theta).abs() < 1e-11);
            for (actual, expected) in map.derivatives(x, y).into_iter().zip([dr, tx, ty]) {
                assert!(
                    (actual - expected).abs() < 1e-7,
                    "{x} {y}: {actual} vs {expected}"
                );
            }
        }
    }
}
