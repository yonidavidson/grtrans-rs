//! DLSODES structure discovery (DPREP) and matrix reuse (DPRJS).
use super::{
    MatrixCapacity, PreprocessPhase, SparseAllocation, SparseAnalysis, SparseLu, SparsePattern,
};
use crate::odepack::{dlsode, Iteration, Method, OdeSession, Options, SolverError, System};

pub enum SparseSource {
    /// MOSS=0. Zero-based row indices for every column.
    Supplied(SparsePattern),
    /// MOSS=1. Discover the pattern from the analytic Jacobian columns.
    Jacobian { threshold: f64 },
    /// MOSS=2. Discover the pattern from perturbations of the RHS.
    Differences { threshold: f64 },
}
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SparseCorrector {
    Functional,
    Analytic,
    Numerical,
    Diagonal,
}

impl SparseCorrector {
    pub(in crate::odepack) fn iteration(self) -> Iteration {
        match self {
            Self::Functional => Iteration::Functional,
            Self::Diagonal => Iteration::Diagonal,
            Self::Analytic | Self::Numerical => Iteration::Chord,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct SparseStats {
    pub nonzeros: usize,
    pub groups: usize,
    pub factorizations: usize,
    pub lower_nonzeros: usize,
    pub upper_nonzeros: usize,
}

impl SparseSource {
    pub(in crate::odepack) fn moss(&self) -> u8 {
        match self {
            Self::Supplied(_) => 0,
            Self::Jacobian { .. } => 1,
            Self::Differences { .. } => 2,
        }
    }
    pub(in crate::odepack) fn integer_words(&self) -> usize {
        match self {
            Self::Supplied(p) => 31 + p.columns.len() + p.supplied_nonzeros,
            _ => 30,
        }
    }
    pub(in crate::odepack) fn discover<const N: usize>(
        self,
        system: &impl System<N>,
        t: f64,
        y: &[f64; N],
        w: &[f64; N],
        initial: bool,
    ) -> Result<SparsePattern, SolverError> {
        let (analytic, threshold) = match self {
            Self::Supplied(p) if p.columns().len() == N => return Ok(p),
            Self::Supplied(_) => return Err(SolverError::InvalidInput),
            Self::Jacobian { threshold } => (true, threshold),
            Self::Differences { threshold } => (false, threshold),
        };
        if !threshold.is_finite() || threshold < 0. {
            return Err(SolverError::InvalidInput);
        }
        let mut trial = if initial {
            std::array::from_fn(|i| y[i] + (1. + 1. / (i + 2) as f64) * (1. / w[i]).copysign(y[i]))
        } else {
            *y
        };
        let base = system.rhs(t, &trial);
        let mut columns = Vec::with_capacity(N);
        for j in 0..N {
            let column = if analytic {
                system
                    .sparse_jacobian_column(t, &trial, j)
                    .ok_or(SolverError::InvalidInput)?
            } else {
                let saved = trial[j];
                let delta = (1. / w[j]).copysign(saved);
                trial[j] += delta;
                let shifted = system.rhs(t, &trial);
                trial[j] = saved;
                std::array::from_fn(|i| (shifted[i] - base[i]) / delta)
            };
            let mut rows = vec![j];
            rows.extend((0..N).filter(|&i| i != j && column[i].abs() > threshold));
            columns.push(rows);
        }
        SparsePattern::new(columns)
    }
}

#[derive(Clone)]
pub(in crate::odepack) struct SparseState {
    pattern: SparsePattern,
    analysis: SparseAnalysis,
    analytic: bool,
    integer_words: usize,
    matrix: Vec<f64>,
    scale: f64,
    min_scale: f64,
    lost: bool,
    last_build: usize,
    pub(in crate::odepack) current: bool,
    pub(in crate::odepack) failure: u8,
    pub(in crate::odepack) stats: SparseStats,
}
impl SparseState {
    pub(in crate::odepack) fn new(
        pattern: SparsePattern,
        analytic: bool,
        integer_words: usize,
    ) -> Self {
        let analysis = pattern.analyze();
        let (lower_nonzeros, upper_nonzeros) = analysis.factor_nonzeros();
        let stats = SparseStats {
            nonzeros: pattern.nonzeros(),
            groups: if analytic { 0 } else { pattern.groups().len() },
            factorizations: 0,
            lower_nonzeros,
            upper_nonzeros,
        };
        Self {
            pattern,
            analysis,
            analytic,
            integer_words,
            matrix: vec![0.; stats.nonzeros],
            scale: 0.,
            min_scale: 0.,
            lost: false,
            last_build: 0,
            current: false,
            failure: 0,
            stats,
        }
    }

    pub(in crate::odepack) fn workspace(
        &self,
        history_words: usize,
    ) -> Result<super::SparseWorkspace, SolverError> {
        self.pattern.workspace(
            &self.analysis,
            self.analytic,
            self.integer_words,
            history_words,
        )
    }
    pub(in crate::odepack) fn factor<const N: usize>(
        &mut self,
        system: &impl System<N>,
        t: f64,
        y: &[f64; N],
        rhs: &[f64; N],
        w: &[f64; N],
        h: f64,
        hl: f64,
        rhs_norm: f64,
        steps: usize,
        ratio: f64,
        rhs_calls: &mut usize,
        jac_calls: &mut usize,
    ) -> Option<SparseLu> {
        let scale = -hl;
        let small = 1000. * f64::EPSILON;
        self.current = self.scale == 0.
            || steps == 0
            || steps >= self.last_build + 50
            || self.failure == 2
            || (self.failure == 1 && (ratio - 1.).abs() < 0.2)
            || (self.lost && scale.abs() / self.min_scale > 0.01 / small);
        if self.current {
            *jac_calls += 1;
            self.last_build = steps;
            self.lost = false;
            self.min_scale = scale.abs();
            if self.analytic {
                let mut pos = 0;
                for (j, rows) in self.pattern.columns().iter().enumerate() {
                    let col = system.sparse_jacobian_column(t, y, j)?;
                    for &i in rows {
                        self.matrix[pos] = col[i] * scale + f64::from(u8::from(i == j));
                        pos += 1;
                    }
                }
            } else {
                let mut r0 = 1000. * h.abs() * f64::EPSILON * N as f64 * rhs_norm;
                if r0 == 0. {
                    r0 = 1.;
                }
                let delta = std::array::from_fn::<_, N, _>(|j| {
                    (f64::EPSILON.sqrt() * y[j].abs()).max(r0 / w[j])
                });
                let mut offsets = Vec::with_capacity(N + 1);
                offsets.push(0);
                for rows in self.pattern.columns() {
                    offsets.push(offsets.last().unwrap() + rows.len());
                }
                for group in self.pattern.groups() {
                    let mut trial = *y;
                    for &j in group {
                        trial[j] += delta[j];
                    }
                    let shifted = system.rhs(t, &trial);
                    *rhs_calls += 1;
                    for &j in group {
                        let factor = scale / delta[j];
                        for (k, &i) in self.pattern.columns()[j].iter().enumerate() {
                            self.matrix[offsets[j] + k] =
                                (shifted[i] - rhs[i]) * factor + f64::from(u8::from(i == j));
                        }
                    }
                }
            }
        } else {
            let ratio = scale / self.scale;
            let mut pos = 0;
            for (j, rows) in self.pattern.columns().iter().enumerate() {
                for &i in rows {
                    let mut v = self.matrix[pos];
                    if i == j {
                        v -= 1.;
                        if v.abs() < small {
                            self.lost = true;
                            self.min_scale = self.min_scale.min(self.scale.abs());
                        }
                    }
                    self.matrix[pos] = v * ratio + f64::from(u8::from(i == j));
                    pos += 1;
                }
            }
        }
        self.scale = scale;
        self.stats.factorizations += 1;
        self.analysis.factor(&self.matrix).ok()
    }
}

/// DLSODES. The method and corrector select the tens and units digits of MF.
/// SparseSource selects the hundreds digit for chord iteration.
pub fn dlsodes<const N: usize>(
    system: &impl System<N>,
    start: f64,
    y: [f64; N],
    target: f64,
    rtol: [f64; N],
    atol: [f64; N],
    options: Options,
    method: Method,
    corrector: SparseCorrector,
    source: impl Into<SparseAllocation<SparseSource>>,
) -> Result<OdeSession<N>, SolverError> {
    if N == 0 || options.bandwidth.is_some() {
        return Err(SolverError::InvalidInput);
    }
    let (source, real_words, limits) = source.into().initial();
    let capacity = MatrixCapacity::check_initial_size(
        real_words,
        N,
        N,
        limits.order(method),
        PreprocessPhase::Initial { history_order: 1 },
        corrector,
        source.moss(),
        false,
    )?;
    let iteration = corrector.iteration();
    let mut solver = dlsode(
        system, start, y, target, rtol, atol, options, method, iteration,
    )?;
    solver.set_step_limits(limits)?;
    solver.saved_sparse = Some(SparseStats::default());
    if iteration == Iteration::Chord {
        let w = super::super::session::weights(&y, &rtol, &atol)?;
        let integer_words = source.integer_words();
        let p = source.discover(system, start, &y, &w, true)?;
        if let Some(capacity) = capacity {
            capacity.check_pattern(&p)?;
        }
        solver.state.sparse = Some(Box::new(SparseState::new(
            p,
            corrector == SparseCorrector::Analytic,
            integer_words,
        )));
    }
    Ok(solver)
}
