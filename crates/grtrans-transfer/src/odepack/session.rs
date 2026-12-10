//! Stateful DLSODA and DLSODE drivers. A session owns the step history that
//! Fortran keeps in common blocks. Cloning it saves a continuation point.
use super::{Explicit, Iteration, Method, StepProblem, Stepper, Strategy, System};
use std::fmt;
mod continuation;
mod sparse;
use continuation::MethodChange;
mod roots;
mod workspace;
pub use roots::{Lsodar, RootOutput};

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Initial step (H0), or zero to have the solver estimate it.
    pub initial_step: f64,
    /// Maximum absolute step (HMAX), or zero for no cap.
    pub max_step: f64,
    /// Accepted internal steps allowed per advance (MXSTEP).
    pub max_steps: usize,
    /// Lower and upper Jacobian bandwidths (ML, MU). None selects dense storage.
    pub bandwidth: Option<(usize, usize)>,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            initial_step: 0.,
            max_step: 0.,
            max_steps: 500,
            bandwidth: None,
        }
    }
}

impl Options {
    pub(super) fn valid_controls<const N: usize>(&self) -> bool {
        self.max_step.is_finite()
            && self.max_step >= 0.
            && self.max_steps > 0
            && self.bandwidth.is_none_or(|(l, u)| {
                l < N
                    && u < N
                    && l.checked_mul(2)
                        .and_then(|v| v.checked_add(u + 1))
                        .and_then(|v| v.checked_mul(N))
                        .is_some()
            })
    }
}

/// Optional HMIN, MXORDN and MXORDS controls. A fixed-method driver uses
/// its method's order limit for MAXORD. Zero selects the native default.
#[derive(Clone, Copy, Debug, Default)]
pub struct StepLimits {
    pub min_step: f64,
    pub adams_order: usize,
    pub bdf_order: usize,
}
impl StepLimits {
    pub(super) fn order(self, method: Method) -> usize {
        let requested = match method {
            Method::Adams => self.adams_order,
            Method::Bdf => self.bdf_order,
        };
        if requested == 0 {
            method.max_order()
        } else {
            requested.min(method.max_order())
        }
    }
}

/// ODEPACK ITASK=1 through 5, respectively.
#[derive(Clone, Copy, Debug)]
pub enum Task {
    At,
    Step,
    Mesh,
    AtBefore(f64),
    StepBefore(f64),
}

/// The two native repeated-step-test failures and the one-based IMXER index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StepFailure {
    /// ISTATE = -4. The local truncation error exceeded the weighted tolerance.
    ErrorTest { component: usize },
    /// ISTATE = -5. A corrector that failed before producing an error vector
    /// (for example, during matrix setup) has no defined component in Rust.
    Convergence { component: Option<usize> },
}

/// Source of a failed initial derivative solve in the linearly implicit drivers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InitialDerivativeFailure {
    Residual(super::ResidualError),
    /// Sparse DLSODIS mass factorization failed.
    SingularMass,
    /// One-based LINPACK INFO from DLSODI (last zero pivot).
    SingularPivot(usize),
    /// One-based index of the first singular diagonal block in DLSOIBT.
    SingularBlock(usize),
}

#[derive(Debug, PartialEq, Eq)]
pub enum SolverError {
    InvalidInput,
    NonpositiveWeight,
    ExcessAccuracy,
    ExcessWork,
    InsufficientWorkspace,
    /// Sparse driver IWORK(17) and matrix preprocessing IPPER (zero for an overall size check).
    SparseWorkspace {
        required: usize,
        preprocess_flag: i32,
    },
    /// Native IWORK(17), IWORK(18) and matrix preprocessing flag when both
    /// array sizes are provided. The bounds describe the stage first reached.
    SparseWorkArrays {
        short: super::SparseWorkArray,
        required_real: usize,
        required_integer: usize,
        preprocess_flag: i32,
    },
    /// DLSODIS rejected a residual during structure discovery with packed work
    /// arrays (ISTATE=-3). The base call has no column. Perturbed columns are
    /// zero-based. The lengths correspond to native IWORK(17:18).
    SparseDiscoveryResidual {
        reason: super::ResidualError,
        column: Option<usize>,
        required_real: usize,
        required_integer: usize,
    },
    /// ISTATE=-8 after successful sparse preprocessing and before the first
    /// step. Packed-array callers can inspect the available workspace outputs.
    SparseInitialDerivative {
        reason: InitialDerivativeFailure,
        workspace: Box<super::SparseWorkspace>,
    },
    /// DLSODI/DLSOIBT rejected the bounded work arrays before the initial solve.
    FixedWorkArrays {
        short: super::WorkArray,
        required_real: usize,
        required_integer: usize,
    },
    /// DLSODI/DLSOIBT ISTATE=-8 with IWORK(17:18) and the native failure location.
    FixedInitialDerivative {
        reason: InitialDerivativeFailure,
        required_real: usize,
        required_integer: usize,
    },
    StepFailed,
    HistoryRange,
    InitialRoot,
    EventFunction,
    SingularMass,
    SingularMatrix,
    Preconditioner,
    ResidualStop,
    ResidualRetry,
}
impl fmt::Display for SolverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::InitialRoot => "DLSODAR event remains zero near the initial time",
            Self::Preconditioner => "Krylov preconditioner reported a fatal error",
            Self::SingularMatrix => "zero pivot in the sparse matrix",
            Self::SingularMass => {
                "singular initial mass matrix; supply a consistent initial derivative"
            }
            Self::ResidualStop => "residual function requested an immediate return",
            Self::ResidualRetry => "residual function rejected the trial state",
            Self::EventFunction => "DLSODAR event function returned a nonfinite value",
            Self::InvalidInput => "invalid ODEPACK dimensions, time, tolerance or step option",
            Self::NonpositiveWeight => "ODEPACK error weight is not positive and finite",
            Self::ExcessAccuracy => "ODEPACK tolerances exceed machine precision",
            Self::SparseWorkspace {
                required,
                preprocess_flag,
            } => {
                return write!(
                f,
                "sparse preprocessing flag {preprocess_flag}, reported real workspace {required}"
            )
            }
            Self::FixedWorkArrays { short, required_real, required_integer } =>
                return write!(f, "short {short:?} work array (required LRW {required_real}, LIW {required_integer})"),
            Self::FixedInitialDerivative { reason, required_real, required_integer } =>
                return write!(f, "initial derivative failed ({reason:?}, LRW {required_real}, LIW {required_integer})"),
            Self::SparseInitialDerivative { reason, workspace } =>
                return write!(f,"DLSODIS initial derivative failed ({reason:?}, LRW {}, LIW {})",workspace.real_words,workspace.integer_words),
            Self::SparseDiscoveryResidual { reason, column, required_real, required_integer } => {
                write!(f, "sparse discovery residual {reason:?} on ")?;
                match column {
                    Some(j) => write!(f, "column {j}")?,
                    None => f.write_str("the base call")?,
                }
                return write!(f, " (LRW {required_real}, LIW {required_integer})");
            }
            Self::SparseWorkArrays {short,required_real,required_integer,preprocess_flag} => return write!(f,"short {short:?} sparse work array (LRW {required_real}, LIW {required_integer}, preprocessing flag {preprocess_flag})"),
            Self::InsufficientWorkspace => "ODEPACK workspace is too short for the current method",
            Self::ExcessWork => "ODEPACK internal step limit reached",
            Self::StepFailed => "ODEPACK could not take an internal step",
            Self::HistoryRange => {
                "requested derivative or time lies outside the available ODEPACK history"
            }
        };
        f.write_str(message)
    }
}
impl std::error::Error for SolverError {}

#[derive(Clone)]
pub struct OdeSession<const N: usize> {
    pub(super) state: Stepper<N>,
    rtol: [f64; N],
    atol: [f64; N],
    max_steps: usize,
    tolerance_scale: Option<f64>,
    time_resolution_warnings: usize,
    method_change: Option<MethodChange>,
    // NYH remains the original leading dimension on a reduced-size continuation.
    pub(in crate::odepack) history_rows: usize,
    workspace_limit: Option<(usize, usize)>,
    // DLSODES retains its last matrix statistics across functional/diagonal phases.
    pub(super) saved_sparse: Option<super::SparseStats>,
}

pub(super) fn weights<const N: usize>(
    y: &[f64; N],
    rtol: &[f64; N],
    atol: &[f64; N],
) -> Result<[f64; N], SolverError> {
    let w = std::array::from_fn(|i| 1. / (atol[i] + rtol[i] * y[i].abs()));
    if w.iter().all(|v| v.is_finite() && *v > 0.) {
        Ok(w)
    } else {
        Err(SolverError::NonpositiveWeight)
    }
}

/// A session initialized for automatic method switching.
pub type Lsoda<const N: usize> = OdeSession<N>;

/// DLSODE driver with fixed Adams or BDF method and selectable corrector.
pub fn dlsode<const N: usize>(
    system: &impl System<N>,
    start: f64,
    y: [f64; N],
    first_target: f64,
    rtol: [f64; N],
    atol: [f64; N],
    options: Options,
    method: Method,
    iteration: Iteration,
) -> Result<OdeSession<N>, SolverError> {
    if options.bandwidth.is_some() && iteration != Iteration::Chord {
        return Err(SolverError::InvalidInput);
    }
    OdeSession::initialize(
        || Ok(system.rhs(start, &y)),
        start,
        y,
        first_target,
        rtol,
        atol,
        options,
        Strategy::Fixed(method, iteration),
    )
}

impl<const N: usize> OdeSession<N> {
    /// Start at the supplied state. The first target determines the direction
    /// and the scale used in the automatic initial step estimate. Repeating
    /// a scalar tolerance across the array gives the corresponding ITOL mode.
    pub fn new(
        system: &impl System<N>,
        start: f64,
        y: [f64; N],
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
    ) -> Result<Self, SolverError> {
        Self::initialize(
            || Ok(system.rhs(start, &y)),
            start,
            y,
            first_target,
            rtol,
            atol,
            options,
            Strategy::Auto,
        )
    }
    pub(super) fn initialize(
        initial_derivative: impl FnOnce() -> Result<[f64; N], SolverError>,
        start: f64,
        y: [f64; N],
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        strategy: Strategy,
    ) -> Result<Self, SolverError> {
        Self::initialize_with_step(
            initial_derivative,
            start,
            y,
            first_target,
            rtol,
            atol,
            options,
            strategy,
            None,
        )
    }

    pub(super) fn initialize_with_step(
        initial_derivative: impl FnOnce() -> Result<[f64; N], SolverError>,
        start: f64,
        y: [f64; N],
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        strategy: Strategy,
        estimate: Option<&dyn Fn(&[f64; N], &[f64; N]) -> (f64, usize)>,
    ) -> Result<Self, SolverError> {
        let delta = first_target - start;
        if N == 0
            || !start.is_finite()
            || !delta.is_finite()
            || delta == 0.
            || !y.iter().all(|v| v.is_finite())
            || !rtol.iter().chain(&atol).all(|v| v.is_finite() && *v >= 0.)
            || !options.valid_controls::<N>()
            || !options.initial_step.is_finite()
            || options.initial_step * delta < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        let w = weights(&y, &rtol, &atol)?;
        let rhs = initial_derivative()?;
        let mut h = options.initial_step;
        let mut extra_calls = 0;
        if h == 0. {
            let scale = start.abs().max(first_target.abs());
            if delta.abs() < 2. * f64::EPSILON * scale {
                return Err(SolverError::InvalidInput);
            }
            if let Some(estimate) = estimate {
                (h, extra_calls) = estimate(&rhs, &w);
            } else {
                let mut tol = rtol.iter().copied().fold(0., f64::max);
                if tol == 0. {
                    for i in 0..N {
                        if y[i] != 0. {
                            tol = tol.max(atol[i] / y[i].abs());
                        }
                    }
                }
                tol = tol.clamp(100. * f64::EPSILON, 0.001);
                let der = strategy.norm(&rhs, &w);
                h = (1. / (tol * scale * scale) + tol * der.powi(2))
                    .sqrt()
                    .recip()
                    .min(delta.abs())
                    .copysign(delta);
            }
        }
        if options.max_step > 0. && h.abs() / options.max_step > 1. {
            h /= h.abs() * (1. / options.max_step);
        }
        if h == 0. || !h.is_finite() {
            return Err(SolverError::StepFailed);
        }
        let mut state = Stepper::new(
            start,
            h,
            options.max_step,
            y,
            rhs,
            options.bandwidth,
            strategy,
        );
        state.rhs_calls += extra_calls;
        Ok(Self {
            state,
            rtol,
            atol,
            max_steps: options.max_steps,
            tolerance_scale: None,
            time_resolution_warnings: 0,
            method_change: None,
            history_rows: N,
            workspace_limit: None,
            saved_sparse: None,
        })
    }

    /// Set optional step and order bounds before the first successful step.
    pub fn set_step_limits(&mut self, limits: StepLimits) -> Result<(), SolverError> {
        if self.steps() != 0 || !limits.min_step.is_finite() || limits.min_step < 0. {
            return Err(SolverError::InvalidInput);
        }
        if let (Some(capacity), Strategy::Fixed(method, iteration)) =
            (self.workspace_limit, self.state.strategy)
        {
            let needed = self.fixed_work_lengths(method, iteration, limits, self.state.bandwidth);
            Self::require_fixed_capacity(capacity, needed)?;
        }
        self.state.limits = limits;
        Ok(())
    }

    /// Last RWORK(14) recommendation after ExcessAccuracy.
    pub fn tolerance_scale(&self) -> Option<f64> {
        self.tolerance_scale
    }

    /// NHNIL: number of proposed internal steps too small to change the mesh
    /// timestamp in floating-point arithmetic. The driver still attempts them.
    pub fn time_resolution_warnings(&self) -> usize {
        self.time_resolution_warnings
    }

    /// Diagnostic from the most recent attempt to take an internal step.
    pub fn step_failure(&self) -> Option<StepFailure> {
        self.state.step_failure
    }

    /// Replace the per-component tolerances for subsequent advances.
    pub fn set_tolerances(&mut self, rtol: [f64; N], atol: [f64; N]) -> Result<(), SolverError> {
        if !rtol.iter().chain(&atol).all(|v| v.is_finite() && *v >= 0.) {
            return Err(SolverError::InvalidInput);
        }
        weights(&self.state.history[0], &rtol, &atol)?;
        self.rtol = rtol;
        self.atol = atol;
        Ok(())
    }

    /// Current internal time. An interpolated output can precede this point.
    pub fn time(&self) -> f64 {
        self.state.time
    }
    pub fn sparse_stats(&self) -> Option<super::SparseStats> {
        self.state
            .sparse
            .as_ref()
            .map(|s| s.stats)
            .or(self.state.implicit_stats)
            .or(self.saved_sparse)
    }
    pub(super) fn mesh_weights(&self) -> Result<[f64; N], SolverError> {
        weights(&self.state.history[0], &self.rtol, &self.atol)
    }

    pub fn steps(&self) -> usize {
        self.state.steps
    }
    /// ODEPACK's ACOR estimate at the last accepted mesh point. Interpolated
    /// returns and events within that step retain the same estimate.
    pub fn local_error(&self) -> Option<&[f64; N]> {
        (self.state.steps > 0).then_some(&self.state.local_error)
    }
    pub fn last_step(&self) -> f64 {
        self.state.last_step
    }
    /// Proposed next step, including its integration direction (RWORK(12)).
    pub fn next_step(&self) -> f64 {
        self.state.h
    }
    pub fn order(&self) -> usize {
        self.state.order
    }

    pub fn last_order(&self) -> usize {
        self.state.last_order
    }
    pub fn last_method(&self) -> Method {
        self.state.last_method
    }
    pub fn method(&self) -> Method {
        self.state.method
    }
    pub fn last_switch_time(&self) -> f64 {
        self.state.switch_time
    }
    pub fn evaluations(&self) -> (usize, usize) {
        (self.state.rhs_calls, self.state.jac_calls)
    }
    /// DINTDY. Return derivative k from the polynomial over the last successful step.
    pub fn derivative(&self, t: f64, k: usize) -> Result<[f64; N], SolverError> {
        let s = &self.state;
        let slack = 100. * f64::EPSILON * (s.time.abs() + s.last_step.abs()).copysign(s.last_step);
        let first = s.time - s.last_step - slack;
        if s.steps == 0 || k > s.order || !t.is_finite() || (t - first) * (t - s.time) > 0. {
            return Err(SolverError::HistoryRange);
        }
        if k == 0 {
            return Ok(s.interpolate(t));
        }
        let point = (t - s.time) / s.h;
        let mut v = [0.; N];
        for j in (k..=s.order).rev() {
            let coefficient = ((j - k + 1)..=j).fold(1., |v, n| v * n as f64);
            for (entry, y) in v.iter_mut().zip(s.history[j]) {
                *entry = coefficient * y + point * *entry;
            }
        }
        Ok(v.map(|y| y * s.h.powi(-(k as i32))))
    }

    /// Continue with the same differential equations. Step modes return the
    /// actual mesh time. Passing the latest target again is valid for one-step calls.
    pub fn advance(
        &mut self,
        system: &impl System<N>,
        target: f64,
        task: Task,
    ) -> Result<(f64, [f64; N]), SolverError> {
        if matches!(
            self.state.strategy,
            Strategy::Implicit(_) | Strategy::Krylov(_)
        ) {
            return Err(SolverError::InvalidInput);
        }
        self.advance_problem(&Explicit(system), target, task)
    }

    pub(super) fn advance_problem(
        &mut self,
        problem: &impl StepProblem<N>,
        target: f64,
        task: Task,
    ) -> Result<(f64, [f64; N]), SolverError> {
        let sign = self.state.h.signum();
        let barrier = match task {
            Task::AtBefore(t) | Task::StepBefore(t) => Some(t),
            _ => None,
        };
        let one = matches!(task, Task::Step | Task::StepBefore(_));
        if !target.is_finite() || (self.state.steps == 0 && (target - self.time()) * sign < 0.) {
            return Err(SolverError::InvalidInput);
        }
        if let Some(t) = barrier {
            if !t.is_finite()
                || (t - self.time()) * sign < 0.
                || ((!one || self.state.steps == 0) && (t - target) * sign < 0.)
            {
                return Err(SolverError::InvalidInput);
            }
        }
        let prior = self.state.steps;
        loop {
            let s = &self.state;
            if !one && (s.time - target) * sign >= 0. {
                if target == s.time {
                    return Ok((target, s.history[0]));
                }
                let y = self.derivative(target, 0)?;
                if matches!(task, Task::Mesh) {
                    return Ok((s.time, s.history[0]));
                }
                return Ok((target, y));
            }
            if let Some(t) = barrier {
                let near = (s.time - t).abs() <= 100. * f64::EPSILON * (s.time.abs() + s.h.abs());
                if near {
                    return Ok((t, s.history[0]));
                }
            }
            if one && s.steps > prior {
                return Ok((s.time, s.history[0]));
            }
            if let Some(capacity) = self.workspace_limit {
                self.check_work_lengths(capacity)?;
            }
            if s.steps - prior >= self.max_steps {
                return Err(SolverError::ExcessWork);
            }
            let barrier_ratio = barrier
                .filter(|&t| (s.time + s.h * (1. + 4. * f64::EPSILON) - t) * sign > 0.)
                .map(|t| (t - s.time) * (1. - 4. * f64::EPSILON) / s.h);
            let w = weights(&self.state.history[0], &self.rtol, &self.atol)?;
            let scale = self.state.strategy.norm(&self.state.history[0], &w) * f64::EPSILON;
            if scale > 1. {
                self.tolerance_scale = Some(2. * scale);
                return Err(SolverError::ExcessAccuracy);
            }
            if let Some(change) = self.method_change.take() {
                self.apply_method_change(change, &w, barrier_ratio);
            } else if let Some(ratio) = barrier_ratio {
                self.state.rescale(ratio);
            }
            if self.time() + self.state.h == self.time() {
                self.time_resolution_warnings += 1;
            }
            self.state.step(problem, &w)?;
        }
    }
}
