//! ODEPACK continuation with a changed method, workspace layout or NEQ.
use super::{Iteration, Method, OdeSession, Options, SolverError, StepLimits, Stepper, Strategy};

#[derive(Clone, Copy)]
pub(super) struct MethodChange {
    pub(super) strategy: Strategy,
    options: Options,
    limits: StepLimits,
}

impl<const N: usize> OdeSession<N> {
    /// Request an ISTATE=3 change for dense, diagonal or banded DLSODE.
    /// The next internal step reuses the accepted Nordsieck history. H0 only
    /// applies on initialization. A target inside the current step can still
    /// be interpolated before the new method takes its first step.
    pub fn reconfigure_dlsode(
        &mut self,
        method: Method,
        iteration: Iteration,
        options: Options,
        limits: StepLimits,
    ) -> Result<(), SolverError> {
        if !matches!(self.state.strategy, Strategy::Fixed(..))
            || self.saved_sparse.is_some()
            || options.bandwidth.is_some() && iteration != Iteration::Chord
        {
            return Err(SolverError::InvalidInput);
        }
        self.queue_method_change(Strategy::Fixed(method, iteration), options, limits)
    }

    pub(in crate::odepack) fn queue_method_change(
        &mut self,
        strategy: Strategy,
        options: Options,
        limits: StepLimits,
    ) -> Result<(), SolverError> {
        if self.steps() == 0
            || !options.valid_controls::<N>()
            || !limits.min_step.is_finite()
            || limits.min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        if let (Some(capacity), Strategy::Fixed(method, iteration)) =
            (self.workspace_limit, strategy)
        {
            let needed = self.fixed_work_lengths(method, iteration, limits, options.bandwidth);
            Self::require_fixed_capacity(capacity, needed)?;
        }
        self.max_steps = options.max_steps;
        self.method_change = Some(MethodChange {
            strategy,
            options,
            limits,
        });
        Ok(())
    }

    /// Continue DLSODE with the first M components of the accepted history.
    /// The returned independent session accepts System<M>. ODEPACK permits a
    /// strictly smaller positive NEQ on this path.
    pub fn reduce_dlsode<const M: usize>(
        &self,
        method: Method,
        iteration: Iteration,
        options: Options,
        limits: StepLimits,
    ) -> Result<OdeSession<M>, SolverError> {
        if M == 0
            || M >= N
            || self.saved_sparse.is_some()
            || !matches!(self.state.strategy, Strategy::Fixed(..))
        {
            return Err(SolverError::InvalidInput);
        }
        let mut reduced = self.reduced_history(options);
        reduced.reconfigure_dlsode(method, iteration, options, limits)?;
        Ok(reduced)
    }

    /// Change DLSODA's Jacobian layout, step bounds and per-call work limit
    /// after an accepted step (ISTATE=3). H0 and order caps apply only at start.
    pub fn reconfigure_lsoda(
        &mut self,
        options: Options,
        min_step: f64,
    ) -> Result<(), SolverError> {
        if self.steps() == 0
            || self.state.strategy != Strategy::Auto
            || !options.valid_controls::<N>()
            || !min_step.is_finite()
            || min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        if let Some(capacity) = self.workspace_limit {
            self.check_work_lengths_for(capacity, options.bandwidth)?;
        }
        self.max_steps = options.max_steps;
        self.state.limits.min_step = min_step;
        self.state.inverse_max_step = if options.max_step == 0. {
            0.
        } else {
            options.max_step.recip()
        };
        self.state.bandwidth = options.bandwidth;
        self.state.chord = None;
        self.restart_after_parameter_change();
        Ok(())
    }

    /// Continue DLSODA with the first M equations, retaining its original
    /// history leading dimension, order bounds and method-switching history.
    pub fn reduce_lsoda<const M: usize>(
        &self,
        options: Options,
        min_step: f64,
    ) -> Result<OdeSession<M>, SolverError> {
        if M == 0 || M >= N || self.state.strategy != Strategy::Auto {
            return Err(SolverError::InvalidInput);
        }
        let mut reduced = self.reduced_history(options);
        reduced.reconfigure_lsoda(options, min_step)?;
        Ok(reduced)
    }

    pub(in crate::odepack) fn reduced_history<const M: usize>(
        &self,
        options: Options,
    ) -> OdeSession<M> {
        let history = std::array::from_fn(|k| {
            if k > self.state.order {
                [0.; M]
            } else {
                std::array::from_fn(|i| self.state.history[k][i])
            }
        });
        let old = &self.state;
        let mut state = Stepper::new(
            old.time,
            old.h,
            options.max_step,
            history[0],
            [0.; M],
            options.bandwidth,
            old.strategy,
        );
        state.history = history;
        state.method = old.method;
        state.order = old.order;
        state.steps = old.steps;
        state.last_step = old.last_step;
        state.last_order = old.last_order;
        state.last_method = old.last_method;
        state.local_error = std::array::from_fn(|i| old.local_error[i]);
        state.switch_time = old.switch_time;
        state.rhs_calls = old.rhs_calls;
        state.jac_calls = old.jac_calls;
        state.order_wait = old.order_wait;
        state.growth_limit = old.growth_limit;
        state.coefficient_ratio = old.coefficient_ratio;
        state.convergence_rate = old.convergence_rate;
        state.last_jac = old.last_jac;
        state.limits = old.limits;
        state.switch_count = old.switch_count;
        state.pdest = old.pdest;
        state.pdlast = old.pdlast;
        state.pdnorm = old.pdnorm;
        state.stability_limited = old.stability_limited;
        state.krylov_stats = old.krylov_stats;
        state.corrector_switch = old.corrector_switch;
        OdeSession {
            state,
            rtol: std::array::from_fn(|i| self.rtol[i]),
            atol: std::array::from_fn(|i| self.atol[i]),
            method_change: None,
            history_rows: self.history_rows,
            workspace_limit: self.workspace_limit,
            saved_sparse: self.sparse_stats().filter(|_| self.saved_sparse.is_some()),
            max_steps: self.max_steps,
            tolerance_scale: self.tolerance_scale,
            time_resolution_warnings: self.time_resolution_warnings,
        }
    }

    pub(in crate::odepack) fn fixed_history_words(&self) -> usize {
        let (method, limits) = self
            .method_change
            .map_or((self.method(), self.state.limits), |c| {
                (c.strategy.initial_method(), c.limits)
            });
        self.history_words_for(method, limits)
    }

    pub(in crate::odepack) fn history_words_for(
        &self,
        method: Method,
        limits: StepLimits,
    ) -> usize {
        (limits.order(method) + 1) * self.history_rows
    }

    /// DLSODE's required (real, integer) workspace lengths (IWORK(17:18)).
    /// These use the original NYH even after reducing the number of equations.
    pub fn dlsode_work_lengths(&self) -> Option<(usize, usize)> {
        if self.saved_sparse.is_some() {
            return None;
        }
        let (strategy, limits, band) = self.method_change.map_or(
            (self.state.strategy, self.state.limits, self.state.bandwidth),
            |c| (c.strategy, c.limits, c.options.bandwidth),
        );
        let Strategy::Fixed(method, iteration) = strategy else {
            return None;
        };
        Some(self.fixed_work_lengths(method, iteration, limits, band))
    }

    pub(super) fn fixed_work_lengths(
        &self,
        method: Method,
        iteration: Iteration,
        limits: StepLimits,
        band: Option<(usize, usize)>,
    ) -> (usize, usize) {
        let matrix = match iteration {
            Iteration::Functional => 0,
            Iteration::Diagonal => N + 2,
            Iteration::Chord => band.map_or_else(|| N * N, |(l, u)| (2 * l + u + 1) * N) + 2,
        };
        let real = 20 + (limits.order(method) + 1) * self.history_rows + matrix + 3 * N;
        let integer = if iteration == Iteration::Chord {
            20 + N
        } else {
            20
        };
        (real, integer)
    }

    pub(super) fn apply_method_change(
        &mut self,
        change: MethodChange,
        weights: &[f64; N],
        barrier_ratio: Option<f64>,
    ) {
        let s = &mut self.state;
        let previous = s.method;
        let old_order = s.order;
        let method = change.strategy.initial_method();
        let order = old_order.min(change.limits.order(method));
        let old_el = previous.table().el[old_order][0];
        s.method = method;
        s.strategy = change.strategy;
        s.limits = change.limits;
        s.bandwidth = change.options.bandwidth;
        s.inverse_max_step = if change.options.max_step == 0. {
            0.
        } else {
            1. / change.options.max_step
        };
        s.chord = None;
        s.refresh = true;
        s.order_wait = s.order_wait.max(2);
        s.order = order;
        s.coefficient_ratio *= s.method.table().el[order][0] / old_el;
        if previous != s.method {
            s.order_wait = order + 1;
        }
        if order < old_order {
            // DLSODE saves YH(:,MAXORD+2) before changing the workspace layout.
            // DCFODE(BDF) overwrites only orders 1..5 of a former Adams table.
            let tables = if order + 1 > s.method.max_order() {
                previous.table()
            } else {
                s.method.table()
            };
            let norm = s.strategy.norm(&s.history[order + 1], weights) / tables.test[order + 1][0];
            let down = (1. / (1.3 * norm.powf(1. / (order + 1) as f64) + 0.0000013)).min(1.);
            if let Some(ratio) = barrier_ratio {
                s.rescale(down.min(ratio));
            } else {
                s.rescale_step(down);
            }
        } else if let Some(ratio) = barrier_ratio {
            s.rescale(ratio);
        }
    }
}
