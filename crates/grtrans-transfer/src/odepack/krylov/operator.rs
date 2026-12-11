//! Standalone matrix-free operations from the ODEPACK Krylov correctors.
use super::{
    linear::Linear, KrylovMethod, KrylovOptions, KrylovStats, KrylovSystem, PreconditionerError,
    Preconditioning, SolverError,
};

/// The matrix I − h·el0·J at a single ODE state, with inverse error weights.
pub struct KrylovMatrix<'a, const N: usize> {
    pub(super) system: &'a dyn KrylovSystem<N>,
    pub(super) time: f64,
    pub(super) y: &'a [f64; N],
    pub(super) rhs: &'a [f64; N],
    pub(super) weights: &'a [f64; N],
    pub(super) hl: f64,
}

/// Correction and DSOLPK counters for one Newton linear solve.
#[derive(Clone, Debug)]
pub struct KrylovSolve<const N: usize> {
    pub correction: Result<[f64; N], PreconditionerError>,
    pub rhs_evaluations: usize,
    pub statistics: KrylovStats,
}
impl<'a, const N: usize> KrylovMatrix<'a, N> {
    pub fn new(
        system: &'a dyn KrylovSystem<N>,
        time: f64,
        y: &'a [f64; N],
        rhs: &'a [f64; N],
        weights: &'a [f64; N],
        hl: f64,
    ) -> Result<Self, SolverError> {
        if N == 0
            || !time.is_finite()
            || !hl.is_finite()
            || y.iter().chain(rhs).any(|v| !v.is_finite())
            || weights.iter().any(|&v| !v.is_finite() || v <= 0.)
        {
            return Err(SolverError::InvalidInput);
        }
        Ok(Self {
            system,
            time,
            y,
            rhs,
            weights,
            hl,
        })
    }

    /// DPKSET with None, or DSETPK with Some(reuse). Both native setup routines
    /// treat a nonzero callback status as a recoverable setup failure.
    pub fn setup(&self, reuse: Option<bool>) -> Result<(), PreconditionerError> {
        match reuse {
            None => self
                .system
                .setup(self.time, self.y, self.weights, self.rhs, self.hl),
            Some(reuse) => self.system.setup_with_reuse(
                self.time,
                self.y,
                self.weights,
                self.rhs,
                self.hl,
                reuse,
            ),
        }
        .map_err(|_| PreconditionerError::Retry)
    }
    fn linear<'b>(
        &'b self,
        opts: KrylovOptions,
        calls: &'b mut usize,
        stats: &'b mut KrylovStats,
    ) -> Linear<'b, N> {
        Linear {
            system: self.system,
            time: self.time,
            y: self.y,
            rhs: self.rhs,
            hl: self.hl,
            opts,
            calls,
            stats,
        }
    }
    /// DATP unscaled finite-difference product for a finite, nonzero search direction.
    pub fn product(&self, p: &[f64; N]) -> Result<[f64; N], PreconditionerError> {
        if p.iter().any(|x| !x.is_finite()) {
            return Err(PreconditionerError::Fatal);
        }
        self.linear(Default::default(), &mut 0, &mut KrylovStats::default())
            .atp(p, self.weights)
    }
    /// DATV on the supplied scaled Krylov vector with the chosen left/right preconditioning.
    /// The supplied weights are used directly, including any 1/√N normalization.
    pub fn scaled_product(
        &self,
        v: &[f64; N],
        side: Preconditioning,
    ) -> Result<[f64; N], PreconditionerError> {
        if v.iter().any(|x| !x.is_finite()) {
            return Err(PreconditionerError::Fatal);
        }
        let options = KrylovOptions {
            preconditioning: side,
            ..Default::default()
        };
        self.linear(options, &mut 0, &mut KrylovStats::default())
            .atv(v, self.weights)
    }

    /// DSOLPK, with the effective residual tolerance DELTA = DELT·EPCON.
    /// The Newton iteration index is zero based. Functional iteration uses no matrix.
    pub fn solve(
        &self,
        b: [f64; N],
        options: KrylovOptions,
        delta: f64,
        newton_iteration: usize,
    ) -> Result<KrylovSolve<N>, SolverError> {
        let options = options.normalized::<N>()?;
        if options.iteration == KrylovMethod::Functional
            || !delta.is_finite()
            || delta < 0.
            || b.iter().any(|v| !v.is_finite())
        {
            return Err(SolverError::InvalidInput);
        }
        let mut calls = 0;
        let mut statistics = KrylovStats::default();
        let correction = self.linear(options, &mut calls, &mut statistics).solve(
            b,
            self.weights,
            delta,
            newton_iteration,
        );
        Ok(KrylovSolve {
            correction,
            rhs_evaluations: calls,
            statistics,
        })
    }
}
