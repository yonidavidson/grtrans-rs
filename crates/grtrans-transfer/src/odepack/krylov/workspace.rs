//! Native DLSODPK and DLSODKR real/integer word counts (IWORK(17:18)).
use super::{Equations, KrylovMethod, Lsodpk};
use crate::odepack::{Method, SolverError, StepLimits};

#[derive(Clone, Copy)]
pub(super) struct WorkBudget {
    capacity: (usize, usize),
    preconditioner: (usize, usize),
}

impl<const N: usize> Equations<'_, N> {
    pub(super) fn work_lengths(
        &self,
        method: Method,
        limits: StepLimits,
        events: usize,
        preconditioner: (usize, usize),
    ) -> Result<(usize, usize), SolverError> {
        let m = self.options.max_dimension;
        let k = self.options.orthogonalization_window;
        let (linear, pivots) = match self.options.iteration {
            KrylovMethod::Functional => (0, 0),
            KrylovMethod::Iom => (N * (m + 2) + m * m, m),
            KrylovMethod::Gmres => (N * (m + 2 + usize::from(k < m)) + (m + 3) * m + 1, 0),
            KrylovMethod::Cg | KrylovMethod::ScaledCg => (5 * N, 0),
            KrylovMethod::User => (2 * N, 0),
        };
        let (vectors, (lwp, liwp)) = if self.options.iteration == KrylovMethod::Functional {
            (3, (0, 0))
        } else {
            (4, preconditioner)
        };
        let base = 20 + N * (limits.order(method) + 1 + vectors) + linear;
        let real = events
            .checked_mul(3)
            .and_then(|g| base.checked_add(g))
            .and_then(|v| v.checked_add(lwp));
        let integer = (30 + pivots).checked_add(liwp);
        real.zip(integer).ok_or(SolverError::InvalidInput)
    }

    pub(super) fn check_budget(
        &self,
        method: Method,
        limits: StepLimits,
        events: usize,
    ) -> Result<(), SolverError> {
        if let Some(budget) = self.budget {
            let (r, i) = self.work_lengths(method, limits, events, budget.preconditioner)?;
            if r > budget.capacity.0 || i > budget.capacity.1 {
                return Err(SolverError::InvalidInput);
            }
        }
        Ok(())
    }

    pub(super) fn set_budget(
        &mut self,
        method: Method,
        limits: StepLimits,
        events: usize,
        capacity: (usize, usize),
        preconditioner: (usize, usize),
    ) -> Result<(), SolverError> {
        let proposed = Self {
            budget: Some(WorkBudget {
                capacity,
                preconditioner,
            }),
            ..*self
        };
        proposed.check_budget(method, limits, events)?;
        self.budget = proposed.budget;
        Ok(())
    }
}

impl<const N: usize> Lsodpk<'_, N> {
    /// Required LRW and LIW, including the callback's (LWP, LIWP) scratch lengths.
    pub fn work_lengths(
        &self,
        preconditioner: (usize, usize),
    ) -> Result<(usize, usize), SolverError> {
        self.eq.work_lengths(
            self.solver.method(),
            self.solver.state.limits,
            0,
            preconditioner,
        )
    }

    /// Apply native LRW/LIW bounds. An insufficient workspace gives ISTATE=-3.
    pub fn set_work_lengths(
        &mut self,
        real: usize,
        integer: usize,
        preconditioner: (usize, usize),
    ) -> Result<(), SolverError> {
        self.eq.set_budget(
            self.solver.method(),
            self.solver.state.limits,
            0,
            (real, integer),
            preconditioner,
        )?;
        if self.solver.steps() > 0 {
            self.solver.restart_after_parameter_change();
        }
        Ok(())
    }
}
