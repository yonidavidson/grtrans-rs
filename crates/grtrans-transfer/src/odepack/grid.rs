//! GRTRANS's scalar-tolerance LSODA wrapper for a sequence of output times.
use super::{Lsoda, Method, Options, SolverError, StepFailure, StepLimits, System, Task};

#[derive(Clone, Copy, Debug, Default)]
pub struct GridControls {
    /// Presence of the original MT argument selects ITASK=4 with TCRIT=max(times).
    pub stop_at_grid_max: bool,
    /// Presence of MXSTEP also enables HMIN and HMAX. Zero uses the native 500-step default.
    pub max_steps: Option<usize>,
    pub min_step: f64,
    pub max_step: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GridReport {
    /// Final native ISTATE. One indicates that no integration step was requested.
    pub status: i32,
    /// RHS calls, Jacobian evaluations, last method (1 Adams, 2 BDF), accepted steps.
    pub stats: [usize; 4],
}

/// Message returned by the original lsoda_err. Other codes have no defined text.
pub fn lsoda_message(status: i32) -> Option<&'static str> {
    Some(match status {
        1 => "LSODA not initialized before call",
        2 => "Integration successful",
        -1 => "Excessive work done this step",
        -2 => "Too much accuracy requested",
        -3 => "Illegal input detected",
        -4 => "Inappropriate input or singularity",
        -5 => "Repeated convergence test failures",
        -6 => "Error weight became zero",
        -7 => "Work arrays too small for new method",
        _ => return None,
    })
}

/// Integrate on the requested grid using the conventions of GRTRANS lsoda_basic.
/// Each output row is one time. A failed integration clears the whole output
/// history and retains the native returned state in `y`. Unset statistics are zero.
pub fn lsoda_basic<const N: usize>(
    system: &impl System<N>,
    y: &mut [f64; N],
    times: &[f64],
    output: &mut [[f64; N]],
    atol: f64,
    rtol: f64,
    controls: GridControls,
) -> GridReport {
    let mut report = GridReport {
        status: -3,
        stats: [0; 4],
    };
    output.fill([0.; N]);
    if times.is_empty() || times.len() != output.len() || N == 0 || !times[0].is_finite() {
        return report;
    }
    let start = times[0];
    let Some(first) = times.iter().position(|&t| t != start) else {
        output.fill(*y);
        report.status = 1;
        return report;
    };
    let mut options = Options::default();
    if let Some(max_steps) = controls.max_steps {
        if !controls.min_step.is_finite() || controls.min_step < 0. {
            return report;
        }
        if max_steps > 0 {
            options.max_steps = max_steps;
        }
        options.max_step = controls.max_step;
    }
    let task = if controls.stop_at_grid_max {
        let critical = times.iter().copied().fold(start, f64::max);
        if (critical - times[first]) * (times[first] - start) < 0. {
            return report;
        }
        Task::AtBefore(critical)
    } else {
        Task::At
    };
    let Ok(mut solver) = Lsoda::new(
        system,
        start,
        *y,
        times[first],
        [rtol; N],
        [atol; N],
        options,
    ) else {
        return report;
    };
    if controls.max_steps.is_some() && controls.min_step > 0. {
        solver
            .set_step_limits(StepLimits {
                min_step: controls.min_step,
                ..Default::default()
            })
            .expect("checked HMIN for a new LSODA session");
    }
    output[..first].fill(*y);
    report.status = 2;
    for (&target, row) in times[first..].iter().zip(&mut output[first..]) {
        match solver.advance(system, target, task) {
            Ok((_, value)) => {
                *row = value;
                *y = value;
            }
            Err(err) => {
                report.status = match err {
                    SolverError::ExcessWork => -1,
                    SolverError::ExcessAccuracy if solver.steps() > 0 => -2,
                    SolverError::NonpositiveWeight if solver.steps() > 0 => -6,
                    SolverError::InsufficientWorkspace => -7,
                    SolverError::StepFailed => match solver.step_failure() {
                        Some(StepFailure::Convergence { .. }) => -5,
                        _ => -4,
                    },
                    _ => -3,
                };
                if report.status != -3 {
                    *y = solver.state.history[0];
                }
                output.fill([0.; N]);
                break;
            }
        }
    }
    let (rhs, jacobian) = solver.evaluations();
    let method = match solver.last_method() {
        Method::Adams => 1,
        Method::Bdf => 2,
    };
    report.stats = [rhs, jacobian, method, solver.steps()];
    report
}
