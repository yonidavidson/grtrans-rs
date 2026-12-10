//! Fixed-method DLSODE continuation with a changed method, workspace layout or NEQ.
use super::{Iteration, Method, OdeSession, Options, SolverError, StepLimits, Stepper, Strategy};

#[derive(Clone, Copy)]
pub(super) struct MethodChange {
    method: Method,
    iteration: Iteration,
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
        if self.steps() == 0
            || !matches!(self.state.strategy, Strategy::Fixed(..))
            || self.state.sparse.is_some()
            || !options.valid_controls::<N>()
            || options.bandwidth.is_some() && iteration != Iteration::Chord
            || !limits.min_step.is_finite()
            || limits.min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        self.max_steps = options.max_steps;
        self.method_change = Some(MethodChange {
            method,
            iteration,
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
            || self.state.sparse.is_some()
            || !matches!(self.state.strategy, Strategy::Fixed(..))
        {
            return Err(SolverError::InvalidInput);
        }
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
        state.switch_time = old.switch_time;
        state.rhs_calls = old.rhs_calls;
        state.jac_calls = old.jac_calls;
        state.order_wait = old.order_wait;
        state.growth_limit = old.growth_limit;
        state.coefficient_ratio = old.coefficient_ratio;
        state.convergence_rate = old.convergence_rate;
        state.last_jac = old.last_jac;
        let mut reduced = OdeSession {
            state,
            rtol: std::array::from_fn(|i| self.rtol[i]),
            atol: std::array::from_fn(|i| self.atol[i]),
            method_change: None,
            history_rows: self.history_rows,
            workspace_limit: self.workspace_limit,
            max_steps: self.max_steps,
            tolerance_scale: self.tolerance_scale,
            time_resolution_warnings: self.time_resolution_warnings,
        };
        reduced.reconfigure_dlsode(method, iteration, options, limits)?;
        Ok(reduced)
    }

    /// DLSODE's required (real, integer) workspace lengths (IWORK(17:18)).
    /// These use the original NYH even after reducing the number of equations.
    pub fn dlsode_work_lengths(&self) -> Option<(usize, usize)> {
        let Strategy::Fixed(m, it) = self.state.strategy else {
            return None;
        };
        if self.state.sparse.is_some() {
            return None;
        }
        let (method, iteration, limits, band) = self
            .method_change
            .map_or((m, it, self.state.limits, self.state.bandwidth), |c| {
                (c.method, c.iteration, c.limits, c.options.bandwidth)
            });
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
        Some((real, integer))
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
        let order = old_order.min(change.limits.order(change.method));
        let old_el = previous.table().el[old_order][0];
        s.method = change.method;
        s.strategy = Strategy::Fixed(change.method, change.iteration);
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
