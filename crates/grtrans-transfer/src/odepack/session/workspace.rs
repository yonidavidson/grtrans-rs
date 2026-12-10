//! Native DLSODA work-array lengths and the recoverable ISTATE=-7 return.
use super::{Method, OdeSession, SolverError, Strategy};

impl<const N: usize> OdeSession<N> {
    fn work_lengths_for(
        &self,
        method: Method,
        bandwidth: Option<(usize, usize)>,
    ) -> (usize, usize) {
        let s = &self.state;
        let history = (s.limits.order(method) + 1) * self.history_rows;
        let base = 20 + history + 3 * N;
        match method {
            Method::Adams => (base, 20),
            Method::Bdf => {
                let matrix = bandwidth.map_or_else(|| N * N, |(l, u)| (2 * l + u + 1) * N);
                (base + matrix + 2, 20 + N)
            }
        }
    }

    /// IWORK(17:18), sufficient real and integer words for either method.
    pub fn lsoda_work_lengths(&self) -> Option<(usize, usize)> {
        if self.state.strategy != Strategy::Auto {
            return None;
        }
        let (stiff, integer) = self.work_lengths_for(Method::Bdf, self.state.bandwidth);
        Some((
            stiff.max(self.work_lengths_for(Method::Adams, self.state.bandwidth).0),
            integer,
        ))
    }

    /// Apply native LRW and LIW limits. The default Rust session owns sufficient
    /// storage for both methods. After a switch, enlarge the bounds and retry
    /// the advance on the same session to continue from the accepted mesh point.
    pub fn set_lsoda_work_lengths(
        &mut self,
        real: usize,
        integer: usize,
    ) -> Result<(), SolverError> {
        if self.state.strategy != Strategy::Auto {
            return Err(SolverError::InvalidInput);
        }
        self.check_work_lengths((real, integer))?;
        self.workspace_limit = Some((real, integer));
        if self.steps() != 0 {
            self.restart_after_parameter_change();
        }
        Ok(())
    }

    pub(super) fn restart_after_parameter_change(&mut self) {
        // ISTATE=3 forces a new Jacobian and postpones an imminent order increase.
        self.state.refresh = true;
        self.state.order_wait = self.state.order_wait.max(2);
    }

    pub(super) fn check_work_lengths(&self, capacity: (usize, usize)) -> Result<(), SolverError> {
        self.check_work_lengths_for(capacity, self.state.bandwidth)
    }

    pub(super) fn check_work_lengths_for(
        &self,
        (real, integer): (usize, usize),
        bandwidth: Option<(usize, usize)>,
    ) -> Result<(), SolverError> {
        let (needed_real, needed_integer) = self.work_lengths_for(self.method(), bandwidth);
        if real >= needed_real && integer >= needed_integer {
            Ok(())
        } else if self.steps() == 0 {
            Err(SolverError::InvalidInput)
        } else {
            Err(SolverError::InsufficientWorkspace)
        }
    }
}
