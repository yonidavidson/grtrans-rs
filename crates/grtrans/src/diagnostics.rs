//! Optional per-pixel output from grtrans_driver.f90 (EXTRA_QUANTS).
use crate::driver::RadTrans;
use grtrans_core::math::tsum;
use grtrans_geodesics::rays::Ray;
use grtrans_physics::{Emis, Fluid};
use grtrans_transfer::calc_opt_depth;

pub(crate) fn count(extra: bool, steps: usize) -> usize {
    match (extra, steps) {
        (false, _) => 0,
        (true, 1) => 7,
        (true, _) => 19,
    }
}

pub(crate) fn integrated(
    ray: &Ray,
    fluid: &Fluid,
    e: &Emis,
    r: &RadTrans,
    tau: &[f64],
) -> [f64; 19] {
    let mut out = [0.0; 19];
    let n = ray.npts;
    // Upstream chooses the last point whenever min(tau) < 1, including the
    // usual zero optical depth at the start of the ray.
    let photosphere = if tau.iter().any(|&t| t < 1.0) {
        n - 1
    } else {
        (0..n)
            .min_by(|&i, &j| (tau[i] - 1.0).abs().total_cmp(&(tau[j] - 1.0).abs()))
            .unwrap()
            .max(1)
    };
    let distance: Vec<_> = ray.lambda.iter().map(|l| ray.lambda[0] - l).collect();
    let depths = [0, 1, 2, 3, 4, 6].map(|index| {
        if index < e.nk {
            let coefficients: Vec<_> = e.kcoef.chunks_exact(e.nk).map(|k| k[index]).collect();
            calc_opt_depth(&distance, &coefficients)
        } else {
            // Scalar transfer has no polarized absorption or Faraday coefficients.
            vec![0.0; n]
        }
    });
    for (value, depth) in out.iter_mut().zip(&depths) {
        *value = depth[photosphere];
    }

    let weights: Vec<_> =
        e.j.chunks_exact(e.neq)
            .zip(tau)
            .map(|(j, t)| j[0] * (-t).exp())
            .collect();
    let normalization = tsum(&ray.lambda, &weights)[photosphere];
    let hemisphere = |i: usize| 1.0_f64.copysign(ray.x[i].data[2].cos());
    for j in 0..8 {
        let weighted: Vec<_> = (0..n)
            .map(|i| {
                let value = match j {
                    0..=2 => ray.x[i].data[j + 1],
                    3 => e.ncgs.get(i).copied().unwrap_or(f64::NAN),
                    4 => e.tcgs.get(i).copied().unwrap_or(f64::NAN),
                    5 => e.bcgs.get(i).copied().unwrap_or(f64::NAN),
                    6 => match (fluid.p.get(i), fluid.bmag.get(i)) {
                        (Some(&pressure), Some(&field)) => {
                            f64::from(pressure) * 2.0 / f64::from(field.powi(2))
                        }
                        _ => f64::NAN,
                    },
                    _ => hemisphere(i),
                };
                weights[i] * value
            })
            .collect();
        out[6 + j] = tsum(&ray.lambda, &weighted)[photosphere] / normalization;
    }

    // Upstream forms this weight from Stokes I and Q in reverse integration
    // order. A zero total weight gives undefined averages.
    let mut total = 0.0;
    for i in 0..r.npts.saturating_sub(1) {
        let index = r.npts - 1 - i;
        let amplitude = |k: usize| r.i[k].hypot(r.i[n + k]);
        let weight = if r.neq == 4 {
            amplitude(index) - amplitude(index - 1)
        } else {
            0.0
        };
        total += weight;
        for (sum, value) in out[14..].iter_mut().zip([
            ray.x[i].data[1],
            ray.x[i].data[2],
            depths[4][i],
            depths[5][i],
            hemisphere(i),
        ]) {
            *sum += weight * value;
        }
    }
    for sum in &mut out[14..] {
        *sum /= total;
    }
    out
}
