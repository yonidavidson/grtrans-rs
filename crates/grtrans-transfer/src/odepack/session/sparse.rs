//! DLSODES ISTATE=3 sparse matrix preprocessing and history changes.
use super::{
    weights, Iteration, Method, OdeSession, Options, SolverError, StepLimits, Strategy, System,
};
use crate::odepack::sparse::SparseState;
use crate::odepack::{SparseCorrector, SparseSource};

impl<const N: usize> OdeSession<N> {
    /// Continue DLSODES on the current mesh with a new sparse structure,
    /// method and corrector. Structure discovery uses the accepted mesh state.
    pub fn reconfigure_dlsodes(
        &mut self,
        system: &impl System<N>,
        method: Method,
        corrector: SparseCorrector,
        source: SparseSource,
        options: Options,
        limits: StepLimits,
    ) -> Result<(), SolverError> {
        if self.saved_sparse.is_none()
            || self.steps() == 0
            || options.bandwidth.is_some()
            || !options.valid_controls::<N>()
            || !limits.min_step.is_finite()
            || limits.min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        let previous = self.sparse_stats().unwrap();
        let iteration = corrector.iteration();
        let sparse = if iteration == Iteration::Chord {
            let y = &self.state.history[0];
            // Only MOSS=2 perturbs the accepted state on continuation.
            let w = match &source {
                SparseSource::Differences { .. } => weights(y, &self.rtol, &self.atol)?,
                _ => [1.; N],
            };
            let pattern = source.discover(system, self.time(), y, &w, false)?;
            let analytic = corrector == SparseCorrector::Analytic;
            let mut matrix = SparseState::new(pattern, analytic);
            matrix.stats.factorizations = previous.factorizations;
            if analytic {
                matrix.stats.groups = previous.groups;
            }
            Some(Box::new(matrix))
        } else {
            None
        };
        self.queue_method_change(Strategy::Fixed(method, iteration), options, limits)?;
        self.saved_sparse = Some(previous);
        self.state.sparse = sparse;
        Ok(())
    }

    /// Reduce the active DLSODES equations while replacing the sparse pattern
    /// and callbacks. Return a separate session with the accepted history.
    pub fn reduce_dlsodes<const M: usize>(
        &self,
        system: &impl System<M>,
        method: Method,
        corrector: SparseCorrector,
        source: SparseSource,
        options: Options,
        limits: StepLimits,
    ) -> Result<OdeSession<M>, SolverError> {
        if M == 0 || M >= N || self.saved_sparse.is_none() {
            return Err(SolverError::InvalidInput);
        }
        let mut smaller = self.reduced_history(options);
        smaller.reconfigure_dlsodes(system, method, corrector, source, options, limits)?;
        Ok(smaller)
    }
}
