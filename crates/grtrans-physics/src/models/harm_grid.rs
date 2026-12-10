//! Upper-corner sampling and BL state reconstruction in IHARM and HARMPI.
use crate::fluid::Fluid;
use grtrans_core::kerr::{blmetric_cov_f32, lnrf_frame_inv_f32};

pub(super) struct Corner {
    pub index: usize,
    pub inside: bool,
    pub taper: f32,
}

pub(super) fn upper_corner(axes: &[Vec<f32>; 3], coords: [f32; 3], a: f32) -> Corner {
    let [x1, x2, phi] = coords;
    let [nx, ny, nz] = axes.each_ref().map(|axis| axis.len());
    let lower = |q: f32, axis: &[f32]| {
        ((q - axis[0]) / (axis[axis.len() - 1] - axis[0]) * (axis.len() - 1) as f32).floor()
            as isize
    };
    let ir = lower(x1, &axes[0]);
    let it = lower(x2, &axes[1]);
    let ip = lower(phi, &axes[2]);
    let upper = |idx: isize, n: usize| idx.saturating_add(1).clamp(0, n as isize - 1) as usize;
    let index =
        (upper(ir, nx) * ny + upper(it, ny)) * nz + (ip + 1).rem_euclid(nz as isize) as usize;
    let inside = x1 > axes[0][0];
    let taper =
        if axes[0][ir.clamp(0, nx as isize - 1) as usize].exp() <= 1.0 + (1.0 - a * a).sqrt() {
            0.001
        } else {
            1.0
        };

    Corner {
        index,
        inside,
        taper,
    }
}

/// Cell columns are density, pressure/energy, u^t, three local velocities and four BL field components.
pub(super) fn assign(
    f: &mut Fluid,
    i: usize,
    cell: &[f32],
    corner: &Corner,
    r: f32,
    theta: f32,
    a: f32,
) {
    let Corner { inside, taper, .. } = *corner;
    f.rho[i] = if inside { cell[0] * taper } else { 0.0 };
    f.p[i] = if inside { cell[1] * taper } else { taper };
    let v = if inside {
        [cell[3], cell[4], cell[5]]
    } else {
        [0.; 3]
    };
    let u0 = if inside { f64::from(cell[2]) } else { 1.0 };
    let (vr, vt, vp) = lnrf_frame_inv_f32(v[0], v[1], v[2], r, a, theta);
    let metric = blmetric_cov_f32(r, theta, a);
    f.u[i].data = [
        u0,
        u0 * f64::from(vr),
        u0 * f64::from(vt),
        u0 * f64::from(vp),
    ];
    f.u[i].assign_metric(metric);
    f.b[i].data = std::array::from_fn(|q| if inside { f64::from(cell[q + 6]) } else { 1.0 });
    f.b[i].assign_metric(metric);
    f.bmag[i] = (f.b[i].dot(&f.b[i]) as f32).max(0.0).sqrt();
}
