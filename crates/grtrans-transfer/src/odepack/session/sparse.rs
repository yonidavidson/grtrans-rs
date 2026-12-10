//! DLSODES ISTATE=3 sparse matrix preprocessing and history changes.
use super::{Iteration, Method, OdeSession, Options, SolverError, StepLimits, Strategy, System};
use crate::odepack::sparse::{MatrixCapacity, PreprocessPhase, SparseAllocation, SparseState};
use crate::odepack::{SparseCorrector, SparseSource};

impl<const N: usize> OdeSession<N> {
    /// Native work lengths and history offset after successful preprocessing.
    /// Chord iterations also return the matrix structure. Functional and
    /// diagonal iterations have no active sparse matrix.
    pub fn dlsodes_workspace(&self) -> Result<crate::odepack::SparseWorkspace, SolverError> {
        if self.saved_sparse.is_none() {
            return Err(SolverError::InvalidInput);
        }
        let history_words = self.fixed_history_words();
        if let Some(matrix) = &self.state.sparse {
            return matrix.workspace(history_words);
        }
        let strategy = self
            .method_change
            .map_or(self.state.strategy, |change| change.strategy);
        let matrix_words = match strategy {
            Strategy::Fixed(_, Iteration::Functional) => 0,
            Strategy::Fixed(_, Iteration::Diagonal) => N + 2,
            _ => return Err(SolverError::InvalidInput),
        };
        Ok(crate::odepack::SparseWorkspace {
            real_words: 20 + matrix_words + history_words + 3 * N,
            integer_words: 30,
            history_offset: 21 + matrix_words,
            structure: None,
        })
    }

    /// Continue DLSODES on the current mesh with a new sparse structure,
    /// method and corrector. Structure discovery uses the accepted mesh state.
    pub fn reconfigure_dlsodes(
        &mut self,
        system: &impl System<N>,
        method: Method,
        corrector: SparseCorrector,
        source: impl Into<SparseAllocation<SparseSource>>,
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
        let (source, real_words) = source.into().change()?;
        let capacity = MatrixCapacity::check_initial_size(
            real_words,
            N,
            self.history_rows,
            limits.order(method),
            PreprocessPhase::Continued {
                order: self.order(),
            },
            corrector,
            source.moss(),
            false,
        )?;
        let previous = self.sparse_stats().unwrap();
        let iteration = corrector.iteration();
        let sparse = if iteration == Iteration::Chord {
            let y = &self.state.history[0];
            // Only MOSS=2 perturbs the accepted state on continuation.
            let w = match &source {
                SparseSource::Differences { .. } => self.mesh_weights()?,
                _ => [1.; N],
            };
            let integer_words = source.integer_words();
            let pattern = source.discover(system, self.time(), y, &w, false)?;
            if let Some(capacity) = capacity {
                capacity.check_pattern(&pattern)?;
            }
            let analytic = corrector == SparseCorrector::Analytic;
            let mut matrix = SparseState::new(pattern, analytic, integer_words);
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
        source: impl Into<SparseAllocation<SparseSource>>,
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
