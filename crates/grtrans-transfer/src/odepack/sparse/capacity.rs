//! DLSODES/DLSODIS work-array bounds for initialization and structural changes.
use super::{SparseCorrector, SparseInputError, SparsePattern, SparseSource};
use crate::odepack::{ImplicitSparseSource, SolverError, StepLimits};

/// Work arrays for one initialization or structural change. Passing a typed
/// sparse source directly lets the driver allocate its own storage.
pub struct SparseAllocation<S> {
    source: SourceInput<S>,
    real_words: Option<usize>,
    initial_order: Option<usize>,
}

enum SourceInput<S> {
    Typed(S),
    Packed {
        iwork: Vec<i32>,
        moss: u8,
        threshold: f64,
    },
}

/// The first insufficient work array identified by the native driver.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SparseWorkArray {
    Real,
    Integer,
}

impl<S> SparseAllocation<S> {
    pub fn with_real_words(source: S, real_words: usize) -> Self {
        Self {
            source: SourceInput::Typed(source),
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

    pub(in crate::odepack) fn initial_limits(&self) -> StepLimits {
        let order = self.initial_order.unwrap_or(0);
        StepLimits {
            adams_order: order,
            bdf_order: order,
            ..Default::default()
        }
    }

    pub(in crate::odepack) fn has_packed_arrays(&self) -> bool {
        matches!(&self.source, SourceInput::Packed { .. })
    }

    fn packed(iwork: impl Into<Vec<i32>>, real_words: usize, moss: u8, threshold: f64) -> Self {
        Self {
            source: SourceInput::Packed {
                iwork: iwork.into(),
                moss,
                threshold,
            },
            real_words: Some(real_words),
            initial_order: None,
        }
    }

    fn prepare<const N: usize>(
        self,
        history_rows: usize,
        max_order: usize,
        phase: PreprocessPhase,
        corrector: SparseCorrector,
        implicit: bool,
        decode: impl FnOnce(&[i32], u8, f64) -> Result<S, SparseInputError>,
        layout: impl FnOnce(&S) -> (u8, usize),
    ) -> Result<(S, Option<MatrixCapacity>), SolverError> {
        if matches!(phase, PreprocessPhase::Continued { .. }) && self.initial_order.is_some() {
            return Err(SolverError::InvalidInput);
        }
        // History retains its original number of rows after a reduction.
        let base = 20 + (max_order + 1) * history_rows + 3 * N;
        let minimum = match corrector {
            SparseCorrector::Functional => 0,
            SparseCorrector::Diagonal => N + 2,
            SparseCorrector::Analytic => 9 * N,
            SparseCorrector::Numerical => 4 * N + 11 * N / 2,
        };
        if self.real_words.is_some_and(|n| n > i32::MAX as usize / 2) {
            return Err(SolverError::InvalidInput);
        }
        let required_real = base + minimum;
        let packed = self.has_packed_arrays();
        let source = match self.source {
            SourceInput::Typed(source) => source,
            SourceInput::Packed {
                iwork,
                moss,
                threshold,
            } => {
                let max_moss = if implicit { 4 } else { 2 };
                if moss > max_moss || !threshold.is_finite() || threshold < 0. {
                    return Err(SolverError::InvalidInput);
                }
                // IWORK(18) initially covers only the pointer prefix. The last
                // pointer gives the next bound once the real-array check passes.
                let reads_pointers = matches!(
                    corrector,
                    SparseCorrector::Analytic | SparseCorrector::Numerical
                ) && (moss == 0 || implicit && moss >= 3);
                let required_integer = if reads_pointers { 31 + N } else { 30 };
                if self.real_words.is_some_and(|lrw| lrw < required_real) {
                    return Err(SolverError::SparseWorkArrays {
                        short: SparseWorkArray::Real,
                        required_real,
                        required_integer,
                        preprocess_flag: 0,
                    });
                }
                decode(&iwork, moss, threshold).map_err(|err| match err {
                    SparseInputError::InvalidInput => SolverError::InvalidInput,
                    SparseInputError::Short { required, .. } => SolverError::SparseWorkArrays {
                        short: SparseWorkArray::Integer,
                        required_real,
                        required_integer: required,
                        preprocess_flag: 0,
                    },
                })?
            }
        };
        let Some(limit) = self.real_words else {
            return Ok((source, None));
        };
        if limit < required_real {
            return Err(SolverError::SparseWorkspace {
                required: required_real,
                preprocess_flag: 0,
            });
        }
        if matches!(
            corrector,
            SparseCorrector::Functional | SparseCorrector::Diagonal
        ) {
            return Ok((source, None));
        }
        let (moss, words) = layout(&source);
        let (order, vectors) = match phase {
            PreprocessPhase::Initial { history_order } => (history_order, 2),
            PreprocessPhase::Continued { order } => {
                (order, if moss == 3 { 1 } else { usize::from(moss) })
            }
        };
        let vectors = if moss == 2 || moss == 4 { 3 } else { vectors };
        let temporary = 20 + (order + 1).min(max_order + 2) * history_rows + vectors * N;
        let capacity = MatrixCapacity {
            limit,
            base,
            minimum,
            temporary,
            corrector,
            implicit_moss: implicit.then_some(moss),
            integer_words: packed.then_some(words),
        };
        Ok((source, Some(capacity)))
    }
}
impl<S> From<S> for SparseAllocation<S> {
    fn from(source: S) -> Self {
        Self {
            source: SourceInput::Typed(source),
            real_words: None,
            initial_order: None,
        }
    }
}

impl SparseAllocation<SparseSource> {
    /// Pass raw DLSODES IWORK and LRW together. The driver checks the real
    /// lower bound before reading any sparse integer descriptor.
    pub fn dlsodes_work_arrays(
        iwork: impl Into<Vec<i32>>,
        real_words: usize,
        moss: u8,
        threshold: f64,
    ) -> Self {
        Self::packed(iwork, real_words, moss, threshold)
    }

    pub(in crate::odepack) fn prepare_explicit<const N: usize>(
        self,
        history_rows: usize,
        max_order: usize,
        phase: PreprocessPhase,
        corrector: SparseCorrector,
    ) -> Result<(SparseSource, Option<MatrixCapacity>), SolverError> {
        self.prepare::<N>(
            history_rows,
            max_order,
            phase,
            corrector,
            false,
            |work, moss, threshold| SparseSource::from_iwork::<N>(work, moss, corrector, threshold),
            |source| (source.moss(), source.integer_words()),
        )
    }
}

impl<'s, const N: usize> SparseAllocation<ImplicitSparseSource<'s, N>> {
    /// Pass raw DLSODIS IWORK and LRW together. MOSS selects the descriptor
    /// layout. The driver selects the discovery method from its corrector.
    pub fn dlsodis_work_arrays(iwork: impl Into<Vec<i32>>, real_words: usize, moss: u8) -> Self {
        Self::packed(iwork, real_words, moss, 0.)
    }

    pub(in crate::odepack) fn prepare_implicit(
        self,
        history_rows: usize,
        max_order: usize,
        phase: PreprocessPhase,
        analytic: bool,
    ) -> Result<(ImplicitSparseSource<'s, N>, Option<MatrixCapacity>), SolverError> {
        let corrector = if analytic {
            SparseCorrector::Analytic
        } else {
            SparseCorrector::Numerical
        };
        self.prepare::<N>(
            history_rows,
            max_order,
            phase,
            corrector,
            true,
            |work, moss, _| ImplicitSparseSource::from_iwork(work, moss),
            |source| (source.moss(analytic), source.integer_words()),
        )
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
    integer_words: Option<usize>,
}

impl MatrixCapacity {
    // DPREPI's residual-failure exit uses less than LWMIN.
    pub(in crate::odepack) fn discovery_work_lengths(&self) -> Option<(usize, usize)> {
        self.integer_words
            .map(|words| (self.base + self.minimum, words))
    }

    pub(in crate::odepack) fn check_implicit_entries(
        &self,
        n: usize,
        entries: usize,
    ) -> Result<(), SolverError> {
        let words = self.limit.saturating_sub(self.temporary);
        // During discovery MOSS=1 and 2 keep a real scratch vector; 3 and 4 use supplied mass columns.
        let reserved = if matches!(self.implicit_moss, Some(1 | 2)) {
            2 * n
        } else {
            0
        };
        if let Some(short) = super::preprocess::short_structure(words, reserved, n, entries) {
            return self.check_report(short);
        }
        Ok(())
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
        self.check_report(report)
    }

    fn check_report(&self, report: super::SparsePreprocessStorage) -> Result<(), SolverError> {
        let required = self.base + self.minimum.max(report.matrix_words);
        if report.flag != 0 || required > self.limit {
            if let Some(required_integer) = self.integer_words {
                return Err(SolverError::SparseWorkArrays {
                    short: SparseWorkArray::Real,
                    required_real: required,
                    required_integer,
                    preprocess_flag: report.flag,
                });
            }
            Err(SolverError::SparseWorkspace {
                required,
                preprocess_flag: report.flag,
            })
        } else {
            Ok(())
        }
    }
}
