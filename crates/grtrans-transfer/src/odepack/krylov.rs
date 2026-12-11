//! DLSODPK preconditioned Krylov integration (Brown and Hindmarsh).
use super::{
    Method, OdeSession, Options, SolverError, StepProblem, Stepper, Strategy, System, Task,
};
mod arnoldi;
mod linear;
mod roots;
mod workspace;
pub(super) use roots::CorrectorSwitch;
pub use roots::{dlhin, Lsodkr};
use workspace::WorkBudget;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KrylovMethod {
    Functional,
    Iom,
    Gmres,
    Cg,
    ScaledCg,
    User,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preconditioning {
    None,
    Left,
    Right,
    Both,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolveSide {
    Direct,
    Left,
    Right,
    Combined,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PreconditionerError {
    Retry,
    Fatal,
}

/// The preconditioner may retain setup data between calls.
pub trait KrylovSystem<const N: usize>: System<N> {
    fn setup(
        &self,
        _t: f64,
        _y: &[f64; N],
        _weights: &[f64; N],
        _rhs: &[f64; N],
        _hl: f64,
    ) -> Result<(), PreconditionerError> {
        Ok(())
    }
    /// DLSODKR passes JOK=1 when the previous Jacobian may be reused.
    fn setup_with_reuse(
        &self,
        t: f64,
        y: &[f64; N],
        weights: &[f64; N],
        rhs: &[f64; N],
        hl: f64,
        _reuse: bool,
    ) -> Result<(), PreconditionerError> {
        self.setup(t, y, weights, rhs, hl)
    }
    fn precondition(
        &self,
        _t: f64,
        _y: &[f64; N],
        _rhs: &[f64; N],
        _hl: f64,
        _side: SolveSide,
        _b: &mut [f64; N],
    ) -> Result<(), PreconditionerError> {
        Ok(())
    }
}
#[derive(Clone, Copy, Debug)]
pub struct KrylovOptions {
    pub iteration: KrylovMethod,
    pub preconditioning: Preconditioning,
    /// JACFLG. Call the preconditioner setup routine when needed.
    pub setup: bool,
    /// MAXL and KMP. Zero selects the upstream default.
    pub max_dimension: usize,
    pub orthogonalization_window: usize,
    /// DELT; zero selects 0.05.
    pub linear_tolerance: f64,
}
impl Default for KrylovOptions {
    fn default() -> Self {
        Self {
            iteration: KrylovMethod::Gmres,
            preconditioning: Preconditioning::None,
            setup: false,
            max_dimension: 0,
            orthogonalization_window: 0,
            linear_tolerance: 0.05,
        }
    }
}
impl KrylovOptions {
    fn normalized<const N: usize>(mut self) -> Result<Self, SolverError> {
        if N == 0 || !self.linear_tolerance.is_finite() || self.linear_tolerance < 0. {
            return Err(SolverError::InvalidInput);
        }
        if self.iteration == KrylovMethod::Functional {
            self.setup = false;
        }
        self.max_dimension = if self.max_dimension == 0 {
            5
        } else {
            self.max_dimension
        }
        .min(N);
        self.orthogonalization_window = if self.orthogonalization_window == 0 {
            self.max_dimension
        } else {
            self.orthogonalization_window.min(self.max_dimension)
        };
        if self.linear_tolerance == 0. {
            self.linear_tolerance = 0.05;
        }
        Ok(self)
    }
}
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct KrylovStats {
    pub nonlinear_iterations: usize,
    pub linear_iterations: usize,
    pub preconditioner_solves: usize,
    pub nonlinear_failures: usize,
    pub linear_failures: usize,
}
#[derive(Clone, Copy)]
struct Equations<'a, const N: usize> {
    system: &'a dyn KrylovSystem<N>,
    options: KrylovOptions,
    budget: Option<WorkBudget>,
}

impl<const N: usize> Equations<'_, N> {
    fn reduce<'b, const M: usize>(
        &self,
        current: &OdeSession<N>,
        system: &'b dyn KrylovSystem<M>,
        events: usize,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(OdeSession<M>, Equations<'b, M>), SolverError> {
        if M == 0 || M >= N {
            return Err(SolverError::InvalidInput);
        }
        let mut solver = current.reduced_history::<M>(options);
        let mut equations = Equations {
            system,
            options: krylov,
            budget: self.budget,
        };
        equations.reconfigure(&mut solver, events, method, krylov, options, limits)?;
        Ok((solver, equations))
    }

    fn reconfigure(
        &mut self,
        solver: &mut OdeSession<N>,
        events: usize,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(), SolverError> {
        if options.bandwidth.is_some() {
            return Err(SolverError::InvalidInput);
        }
        let proposed = Self {
            options: krylov.normalized::<N>()?,
            ..*self
        };
        proposed.check_budget(solver.history_words_for(method, limits), events)?;
        solver.queue_method_change(Strategy::Krylov(method), options, limits)?;
        if proposed.options.iteration == KrylovMethod::Functional {
            if let Some(active) = &mut solver.state.corrector_switch {
                // Functional iteration has no linear solver or Krylov workspace.
                active.newton = false;
            }
        }
        *self = proposed;
        Ok(())
    }
}

impl<const N: usize> StepProblem<N> for Equations<'_, N> {
    fn restart(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.system.rhs(t, y)
    }
    fn correct(
        &self,
        state: &mut Stepper<N>,
        w: &[f64; N],
        _: f64,
    ) -> Result<Option<([f64; N], f64)>, SolverError> {
        let q = state.order;
        let table = state.method.table();
        let el0 = table.el[q][0];
        let test = table.test[q][1];
        let epcon = 0.5 / (q + 2) as f64 * test;
        let switching = state.corrector_switch.is_some();
        let mut drc = (state.coefficient_ratio - 1.).abs();
        if !self.options.setup || state.corrector_switch.is_some_and(|s| !s.newton) {
            drc = 0.;
            state.refresh = false;
            state.convergence_rate = 0.7;
        }
        loop {
            let func = state
                .corrector_switch
                .map_or(self.options.iteration == KrylovMethod::Functional, |s| {
                    !s.newton
                });
            // DSTOKA requests an initial setup when switching to Newton,
            // even when JACFLG disables subsequent scheduled updates.
            let setup = state.refresh && !func && (switching || self.options.setup);
            let mut fresh = setup;
            let mut stiffness = 0_f64;
            let mut slow = 0;
            let mut y = state.history[0];
            let mut rhs = self.system.rhs(state.time, &y);
            state.rhs_calls += 1;
            if setup {
                if let Some(s) = &mut state.corrector_switch {
                    fresh = state.steps == 0
                        || state.steps > s.last_fresh + 50
                        || (s.failure == 1 && drc < 0.2)
                        || s.failure == 2;
                    if fresh {
                        s.last_fresh = state.steps;
                        s.fresh_setups += 1;
                    }
                    drc = 0.;
                }
                state.jac_calls += 1;
                state.refresh = false;
                state.coefficient_ratio = 1.;
                state.last_jac = state.steps;
                state.convergence_rate = 0.7;
                let result = if switching {
                    self.system
                        .setup_with_reuse(state.time, &y, w, &rhs, state.h * el0, !fresh)
                } else {
                    self.system.setup(state.time, &y, w, &rhs, state.h * el0)
                };
                if result.is_err() {
                    return Ok(None);
                }
            }
            let mut correction = [0.; N];
            let mut previous = 0.;
            for m in 0..3 {
                let change = if func {
                    let next = std::array::from_fn(|i| state.h * rhs[i] - state.history[1][i]);
                    let update = std::array::from_fn(|i| next[i] - correction[i]);
                    correction = next;
                    update
                } else {
                    let b = std::array::from_fn(|i| {
                        state.h * rhs[i] - (state.history[1][i] + correction[i])
                    });
                    let rhs_norm = if switching {
                        state.strategy.norm(&b, w)
                    } else {
                        0.
                    };
                    let mut linear = linear::Linear {
                        system: self.system,
                        time: state.time,
                        y: &y,
                        rhs: &rhs,
                        hl: state.h * el0,
                        opts: self.options,
                        calls: &mut state.rhs_calls,
                        stats: state.krylov_stats.as_mut().unwrap(),
                    };
                    linear.stats.nonlinear_iterations += 1;
                    let v = match linear.solve(b, w, self.options.linear_tolerance * epcon, m) {
                        Ok(v) => v,
                        Err(e) => {
                            linear.stats.linear_failures += 1;
                            if e == PreconditionerError::Fatal {
                                return Err(SolverError::Preconditioner);
                            }
                            break;
                        }
                    };
                    if switching {
                        let delta = state.strategy.norm(&v, w);
                        if delta > 1e-8 {
                            stiffness = stiffness.max(rhs_norm / delta);
                        }
                    }
                    for i in 0..N {
                        correction[i] += v[i];
                    }
                    v
                };
                for i in 0..N {
                    y[i] = state.history[0][i] + el0 * correction[i];
                }
                let delta = state.strategy.norm(&change, w);
                let mut rate = 0.05;
                if m > 0 {
                    rate = delta / previous;
                    if switching {
                        rate = rate.max(0.05);
                    }
                    state.convergence_rate = (0.2 * state.convergence_rate).max(rate);
                }
                if delta * (1.5 * state.convergence_rate).min(1.) / epcon <= 1. {
                    if let Some(s) = &mut state.corrector_switch {
                        if s.newton {
                            s.stiffness = 0.5 * (s.stiffness + stiffness);
                        }
                    }
                    let err = if m == 0 {
                        delta
                    } else {
                        state.strategy.norm(&correction, w)
                    };
                    return Ok(Some((correction, err / test)));
                }
                if rate > 0.8 {
                    slow += 1;
                }
                if m == 2
                    || (m >= 1 && delta > 2. * previous)
                    || (switching && (rate > 10. || slow >= 2))
                {
                    break;
                }
                previous = delta;
                rhs = self.system.rhs(state.time, &y);
                state.rhs_calls += 1;
            }
            if let Some(s) = &mut state.corrector_switch {
                s.failure = 1;
                if func && state.steps > 0 && self.options.iteration != KrylovMethod::Functional {
                    s.newton = true;
                    s.stiffness = 1023.;
                    state.refresh = true;
                    continue;
                }
            }
            if func || fresh || !self.options.setup {
                state.convergence_component = Some(super::largest_error_component(&correction, w));
                return Ok(None);
            }
            state.refresh = true;
        }
    }
}

#[derive(Clone)]
pub struct Lsodpk<'a, const N: usize> {
    solver: OdeSession<N>,
    eq: Equations<'a, N>,
}
impl<'a, const N: usize> Lsodpk<'a, N> {
    pub fn new(
        system: &'a dyn KrylovSystem<N>,
        start: f64,
        y: [f64; N],
        target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        method: Method,
        krylov: KrylovOptions,
    ) -> Result<Self, SolverError> {
        if options.bandwidth.is_some() {
            return Err(SolverError::InvalidInput);
        }
        let opts = krylov.normalized::<N>()?;
        let mut solver = OdeSession::initialize(
            || Ok(system.rhs(start, &y)),
            start,
            y,
            target,
            rtol,
            atol,
            options,
            Strategy::Krylov(method),
        )?;
        solver.state.krylov_stats = Some(KrylovStats::default());
        Ok(Self {
            solver,
            eq: Equations {
                system,
                options: opts,
                budget: None,
            },
        })
    }
    /// Continue on the accepted history with a new method, Krylov corrector,
    /// preconditioning settings and order or step bounds (ISTATE=3).
    pub fn reconfigure(
        &mut self,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(), SolverError> {
        self.eq
            .reconfigure(&mut self.solver, 0, method, krylov, options, limits)
    }

    /// Continue with the first M equations. The reduced callback receives the
    /// active components, while the history retains its original leading dimension.
    pub fn reduce<'b, const M: usize>(
        &self,
        system: &'b dyn KrylovSystem<M>,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<Lsodpk<'b, M>, SolverError> {
        let (solver, eq) =
            self.eq
                .reduce(&self.solver, system, 0, method, krylov, options, limits)?;
        Ok(Lsodpk { solver, eq })
    }

    /// Set HMIN and order limits before starting integration.
    pub fn set_step_limits(
        &mut self,
        limits: crate::odepack::StepLimits,
    ) -> Result<(), SolverError> {
        self.eq.check_budget(
            self.solver.history_words_for(self.solver.method(), limits),
            0,
        )?;
        self.solver.set_step_limits(limits)
    }
    /// Change the per-component tolerances for continuation.
    pub fn set_tolerances(&mut self, rtol: [f64; N], atol: [f64; N]) -> Result<(), SolverError> {
        self.solver.set_tolerances(rtol, atol)
    }
    pub fn solver(&self) -> &OdeSession<N> {
        &self.solver
    }
    pub fn statistics(&self) -> KrylovStats {
        self.solver.state.krylov_stats.unwrap()
    }
    pub fn advance(&mut self, target: f64, task: Task) -> Result<(f64, [f64; N]), SolverError> {
        self.solver.advance_problem(&self.eq, target, task)
    }
}
