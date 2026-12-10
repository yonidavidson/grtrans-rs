//! DLSODES/DLSODIS real work-array layout for a single preprocessing call.
use super::{SparseCorrector, SparsePattern};
use crate::odepack::{SolverError, StepLimits};

/// Optional Fortran LRW for one initialization or structural change. Passing
/// the sparse source directly lets the driver allocate its own storage.
pub struct SparseAllocation<S> {
    source: S,
    real_words: Option<usize>,
    initial_order: Option<usize>,
}

impl<S> SparseAllocation<S> {
    pub fn with_real_words(source: S, real_words: usize) -> Self {
        Self {
            source,
            real_words: Some(real_words),
            initial_order: None,
        }
    }
    /// Apply an initial MAXORD before sizing history. On structural changes,
    /// pass the new order through the driver's existing StepLimits argument.
    pub fn with_initial_order(mut self, order: usize) -> Self {
        self.initial_order = Some(order);
        self
    }

    pub(in crate::odepack) fn initial(self) -> (S, Option<usize>, StepLimits) {
        let order = self.initial_order.unwrap_or(0);
        (
            self.source,
            self.real_words,
            StepLimits {
                adams_order: order,
                bdf_order: order,
                ..Default::default()
            },
        )
    }

    pub(in crate::odepack) fn change(self) -> Result<(S, Option<usize>), SolverError> {
        if self.initial_order.is_some() {
            return Err(SolverError::InvalidInput);
        }
        Ok((self.source, self.real_words))
    }
}
impl<S> From<S> for SparseAllocation<S> {
    fn from(source: S) -> Self {
        Self {
            source,
            real_words: None,
            initial_order: None,
        }
    }
}

#[derive(Clone, Copy)]
pub(in crate::odepack) enum PreprocessPhase {
    Initial { history_order: usize },
    Continued { order: usize },
}

pub(in crate::odepack) struct MatrixCapacity {
    limit: usize,
    base: usize,
    minimum: usize,
    temporary: usize,
    corrector: SparseCorrector,
    implicit_moss: Option<u8>,
}

impl MatrixCapacity {
    /// First length check precedes sparsity discovery. On a reduced system,
    /// history_rows stays at the original NEQ, while scratch vectors use n.
    pub(in crate::odepack) fn check_initial_size(
        limit: Option<usize>,
        n: usize,
        history_rows: usize,
        max_order: usize,
        phase: PreprocessPhase,
        corrector: SparseCorrector,
        moss: u8,
        implicit: bool,
    ) -> Result<Option<Self>, SolverError> {
        let Some(limit) = limit else { return Ok(None) };
        if limit > i32::MAX as usize / 2 {
            return Err(SolverError::InvalidInput);
        }
        let base = 20 + (max_order + 1) * history_rows + 3 * n;
        let minimum = match corrector {
            SparseCorrector::Functional => 0,
            SparseCorrector::Diagonal => n + 2,
            SparseCorrector::Analytic => 9 * n,
            SparseCorrector::Numerical => 4 * n + 11 * n / 2,
        };
        if limit < base + minimum {
            return Err(SolverError::SparseWorkspace {
                required: base + minimum,
                preprocess_flag: 0,
            });
        }
        if matches!(
            corrector,
            SparseCorrector::Functional | SparseCorrector::Diagonal
        ) {
            return Ok(None);
        }
        let (order, vectors) = match phase {
            PreprocessPhase::Initial { history_order } => (history_order, 2),
            PreprocessPhase::Continued { order } => {
                (order, if moss == 3 { 1 } else { usize::from(moss) })
            }
        };
        let vectors = if moss == 2 || moss == 4 { 3 } else { vectors };
        let temporary = 20 + (order + 1).min(max_order + 2) * history_rows + vectors * n;
        Ok(Some(Self {
            limit,
            base,
            minimum,
            temporary,
            corrector,
            implicit_moss: implicit.then_some(moss),
        }))
    }

    pub(in crate::odepack) fn check_pattern(
        &self,
        pattern: &SparsePattern,
    ) -> Result<(), SolverError> {
        let words = self.limit.saturating_sub(self.temporary);
        let report = if let Some(moss) = self.implicit_moss {
            pattern.dprepi_storage(words, self.corrector, moss)?
        } else {
            pattern.dprep_storage(words, self.corrector)?
        };
        let required = self.base + self.minimum.max(report.matrix_words);
        if report.flag != 0 || required > self.limit {
            Err(SolverError::SparseWorkspace {
                required,
                preprocess_flag: report.flag,
            })
        } else {
            Ok(())
        }
    }
}
