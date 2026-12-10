//! DLSODKR shares DRCHEK with DLSODAR and DSOLPK with DLSODPK.
use super::{Equations, KrylovOptions, KrylovStats, KrylovSystem};
use crate::odepack::{
    Lsodar, Method, OdeSession, Options, RootOutput, SolverError, Strategy, Task,
};

#[derive(Clone, Copy, Default)]
pub(in crate::odepack) struct CorrectorSwitch {
    pub(super) newton: bool,
    pub(super) stiffness: f64,
    pub(super) last_fresh: usize,
    pub(super) fresh_setups: usize,
    pub(in crate::odepack) failure: usize,
    functional_steps: usize,
}
impl CorrectorSwitch {
    pub(in crate::odepack) fn accept_step(&mut self) {
        if self.newton {
            if self.stiffness < 1.5 {
                self.newton = false;
            }
        } else {
            self.functional_steps += 1;
        }
    }
}

/// DLHIN estimates the initial second derivative using forward trial evaluations.
fn initial_step<const N: usize>(
    system: &dyn KrylovSystem<N>,
    start: f64,
    y: &[f64; N],
    rhs: &[f64; N],
    target: f64,
    atol: &[f64; N],
    w: &[f64; N],
) -> (f64, usize) {
    let distance = target - start;
    let lower = 100. * (f64::EPSILON * start.abs().max(target.abs()));
    let mut upper = 0.1 * distance.abs();
    for i in 0..N {
        let limit = 0.1 * y[i].abs() + atol[i];
        if rhs[i].abs() * upper > limit {
            upper = limit / rhs[i].abs();
        }
    }
    let mut guess = (lower * upper).sqrt();
    if upper < lower {
        return (guess.copysign(distance), 0);
    }
    for iter in 1..=4 {
        let trial = std::array::from_fn(|i| y[i] + guess * rhs[i]);
        let shifted = system.rhs(start + guess, &trial);
        let second: [f64; N] = std::array::from_fn(|i| (shifted[i] - rhs[i]) / guess);
        let norm = super::linear::norm(&second, w);
        let mut next = if norm * upper * upper > 2. {
            (2. / norm).sqrt()
        } else {
            (guess * upper).sqrt()
        };
        let ratio = next / guess;
        let cancellation = iter >= 2 && next > 2. * guess;
        if iter == 4 || (ratio > 0.5 && ratio < 2.) || cancellation {
            if iter < 4 && cancellation {
                next = guess;
            }
            return ((0.5 * next).clamp(lower, upper).copysign(distance), iter);
        }
        guess = next;
    }
    unreachable!()
}

/// Adaptive functional/Newton iteration with roots of user-supplied event functions.
#[derive(Clone)]
pub struct Lsodkr<'a, const N: usize, const G: usize> {
    roots: Lsodar<N, G>,
    eq: Equations<'a, N>,
}
impl<'a, const N: usize, const G: usize> Lsodkr<'a, N, G> {
    pub fn new(
        system: &'a dyn KrylovSystem<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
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
        let eq = Equations {
            system,
            options: krylov.normalized::<N>()?,
            budget: None,
        };
        let estimate =
            |rhs: &[f64; N], w: &[f64; N]| initial_step(system, start, &y, rhs, target, &atol, w);
        let mut solver = OdeSession::initialize_with_step(
            || Ok(system.rhs(start, &y)),
            start,
            y,
            target,
            rtol,
            atol,
            options,
            Strategy::Krylov(method),
            Some(&estimate),
        )?;
        solver.state.krylov_stats = Some(KrylovStats::default());
        solver.state.corrector_switch = Some(CorrectorSwitch::default());
        Ok(Self {
            roots: Lsodar::from_solver(solver, events, start, y)?,
            eq,
        })
    }
    /// Change the fixed integration method and Krylov settings while retaining
    /// the accepted solution, corrector statistics and event history (ISTATE=3).
    pub fn reconfigure(
        &mut self,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: crate::odepack::StepLimits,
    ) -> Result<(), SolverError> {
        self.eq
            .reconfigure(&mut self.roots.solver, G, method, krylov, options, limits)
    }

    /// Continue with the first M equations and preserve the current event search.
    pub fn reduce<'b, const M: usize>(
        &self,
        system: &'b dyn KrylovSystem<M>,
        method: Method,
        krylov: KrylovOptions,
        options: Options,
        limits: crate::odepack::StepLimits,
    ) -> Result<Lsodkr<'b, M, G>, SolverError> {
        let (solver, eq) =
            self.eq
                .reduce(self.solver(), system, G, method, krylov, options, limits)?;
        Ok(Lsodkr {
            roots: self.roots.retain_events(solver),
            eq,
        })
    }

    /// Set HMIN and order limits before starting integration.
    pub fn set_step_limits(
        &mut self,
        limits: crate::odepack::StepLimits,
    ) -> Result<(), SolverError> {
        self.eq.check_budget(
            self.solver()
                .history_words_for(self.solver().method(), limits),
            G,
        )?;
        self.roots.set_step_limits(limits)
    }
    /// Change the per-component tolerances for continuation.
    pub fn set_tolerances(&mut self, rtol: [f64; N], atol: [f64; N]) -> Result<(), SolverError> {
        self.roots.set_tolerances(rtol, atol)
    }
    /// Continue with a new number of event functions after a reported root.
    pub fn with_event_count<const H: usize>(&self) -> Result<Lsodkr<'a, N, H>, SolverError> {
        let history = self.solver().fixed_history_words();
        self.eq.check_budget(history, H)?;
        Ok(Lsodkr {
            roots: self.roots.with_event_count()?,
            eq: self.eq,
        })
    }

    pub fn solver(&self) -> &OdeSession<N> {
        self.roots.solver()
    }
    pub fn statistics(&self) -> KrylovStats {
        self.solver().state.krylov_stats.unwrap()
    }
    /// NSFI and NJEV: accepted functional steps and setups requesting a fresh Jacobian.
    pub fn corrector_statistics(&self) -> (usize, usize) {
        let s = self.solver().state.corrector_switch.unwrap();
        (s.functional_steps, s.fresh_setups)
    }
    pub fn event_evaluations(&self) -> usize {
        self.roots.event_evaluations()
    }
    pub fn advance(
        &mut self,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        target: f64,
        task: Task,
    ) -> Result<RootOutput<N, G>, SolverError> {
        self.roots.advance_for(&self.eq, events, target, task)
    }
}

impl<const N: usize, const G: usize> Lsodkr<'_, N, G> {
    /// Required LRW and LIW, including event history and callback scratch lengths.
    pub fn work_lengths(
        &self,
        preconditioner: (usize, usize),
    ) -> Result<(usize, usize), SolverError> {
        let history = self.solver().fixed_history_words();
        self.eq.work_lengths(history, G, preconditioner)
    }

    /// Apply native LRW/LIW bounds, also checked when changing the event count.
    pub fn set_work_lengths(
        &mut self,
        real: usize,
        integer: usize,
        preconditioner: (usize, usize),
    ) -> Result<(), SolverError> {
        let history = self.solver().fixed_history_words();
        self.eq
            .set_budget(history, G, (real, integer), preconditioner)?;
        if self.solver().steps() > 0 {
            self.roots.solver.restart_after_parameter_change();
        }
        Ok(())
    }
}
