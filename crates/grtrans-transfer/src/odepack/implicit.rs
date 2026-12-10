//! DLSODI for linearly implicit systems A(t,y) y' = g(t,y).
use super::block::Blocks;
use super::{InitialDerivativeFailure, StepLimits, WorkArray};
use super::{SparseAnalysis, SparsePattern, SparseStats};
use std::collections::BTreeMap;
use std::sync::Arc;
mod sparse;
use super::{
    BandMatrix, Chord, Factorization, Method, OdeSession, Options, SolverError, StepProblem,
    Stepper, Strategy, Task,
};
pub use sparse::{dlsodis, ImplicitSparseSource};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResidualPurpose {
    /// IRES=1, the residual g(t,y) - A(t,y) s.
    Full,
    /// IRES=-1, only differences in y at fixed s are needed for the Jacobian.
    Difference,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResidualError {
    /// IRES=2, return control to the caller.
    Stop,
    /// IRES=3, reject the trial state.
    Retry,
}
impl From<ResidualError> for SolverError {
    fn from(error: ResidualError) -> Self {
        match error {
            ResidualError::Stop => Self::ResidualStop,
            ResidualError::Retry => Self::ResidualRetry,
        }
    }
}

/// Fixed-storage linearly implicit solver. DLSODI uses the bandwidth in
/// Options. DLSOIBT uses at least four equal-size blocks.
#[derive(Clone, Copy, Debug)]
pub enum FixedImplicitDriver {
    Dlsodi,
    Dlsoibt { block_size: usize },
}

/// Matrix passed to the ADDA and JAC callbacks. Coordinates use zero-based
/// mathematical row and column indices in both dense and compact band storage.
pub struct ImplicitMatrix<const N: usize>(Storage<N>);
#[derive(Clone)]
enum Layout {
    Dense,
    Band(usize, usize),
    Block(usize),
    Sparse(Arc<SparseLayout>),
}
impl Layout {
    fn work_lengths<const N: usize>(&self, history: usize) -> Option<(usize, usize)> {
        let matrix = match *self {
            Self::Dense => N * N,
            Self::Band(l, u) => (2 * l + u + 1) * N,
            Self::Block(m) => 3 * m * N,
            Self::Sparse(_) => return None,
        };
        Some((22 + history + matrix + 3 * N, 20 + N))
    }

    fn check_capacity<const N: usize>(
        &self,
        capacity: Option<(usize, usize)>,
        history: usize,
    ) -> Result<(), SolverError> {
        if let Some(words) = capacity {
            let needed = self
                .work_lengths::<N>(history)
                .ok_or(SolverError::InvalidInput)?;
            OdeSession::<N>::require_fixed_capacity(words, needed)?;
        }
        Ok(())
    }

    fn each_group(
        &self,
        n: usize,
        mut visit: impl FnMut(&[usize]) -> Result<(), SolverError>,
    ) -> Result<(), SolverError> {
        let width = match *self {
            Self::Dense => n,
            Self::Band(l, u) => (l + u + 1).min(n),
            Self::Block(m) => 3 * m,
            Self::Sparse(ref s) => {
                for group in s.pattern.groups() {
                    visit(group)?;
                }
                return Ok(());
            }
        };
        let mut group = Vec::new();
        for start in 0..width {
            group.clear();
            group.extend((start..n).step_by(width));
            visit(&group)?;
        }
        Ok(())
    }
    fn each_row(&self, col: usize, n: usize, mut visit: impl FnMut(usize)) {
        let range = match *self {
            Self::Dense => 0..n,
            Self::Band(l, u) => col.saturating_sub(u)..(col + l + 1).min(n),
            Self::Block(m) => {
                let k = col / m;
                let nb = n / m;
                let lo = if k == 2 { 0 } else { k.saturating_sub(1) };
                let hi = if k == nb - 3 { nb } else { (k + 2).min(nb) };
                lo * m..hi * m
            }
            Self::Sparse(ref s) => {
                for &i in &s.pattern.columns()[col] {
                    visit(i);
                }
                return;
            }
        };
        range.for_each(visit);
    }
}

struct SparseLayout {
    integer_words: usize,
    pattern: SparsePattern,
    analysis: SparseAnalysis,
    positions: Vec<BTreeMap<usize, usize>>,
}

enum Storage<const N: usize> {
    Dense(Box<[[f64; N]; N]>),
    Band(BandMatrix),
    Block(Blocks),
    Sparse(Arc<SparseLayout>, Vec<f64>),
    Discover(Vec<BTreeMap<usize, f64>>),
}
impl<const N: usize> ImplicitMatrix<N> {
    fn zero(layout: &Layout) -> Self {
        Self(match *layout {
            Layout::Band(lower, upper) => Storage::Band(BandMatrix::new(N, lower, upper)),
            Layout::Block(m) => Storage::Block(Blocks::new(N, m)),
            Layout::Sparse(ref s) => Storage::Sparse(s.clone(), vec![0.; s.pattern.nonzeros()]),
            Layout::Dense => Storage::Dense(Box::new([[0.; N]; N])),
        })
    }

    pub fn add(&mut self, row: usize, col: usize, value: f64) {
        match &mut self.0 {
            Storage::Dense(a) => a[row][col] += value,
            Storage::Discover(columns) => {
                assert!(row < N);
                *columns[col].entry(row).or_default() += value;
            }
            Storage::Sparse(s, values) => {
                if let Some(&i) = s.positions[col].get(&row) {
                    values[i] += value;
                }
            }
            Storage::Band(a) => a.add(row, col, value),
            Storage::Block(a) => a.add(row, col, value),
        }
    }

    fn scale(&mut self, factor: f64) {
        match &mut self.0 {
            Storage::Dense(a) => {
                for v in a.iter_mut().flatten() {
                    *v *= factor;
                }
            }
            Storage::Block(a) => a.scale(factor),
            Storage::Sparse(_, v) => v.iter_mut().for_each(|x| *x *= factor),
            Storage::Discover(_) => unreachable!("discovery collects entries only"),
            Storage::Band(a) => {
                for v in &mut a.data {
                    *v *= factor;
                }
            }
        }
    }

    fn factor(self) -> Result<Factorization<N>, InitialDerivativeFailure> {
        match self.0 {
            Storage::Dense(a) => Chord::factor_rows(N, a.into_iter().flatten().collect())
                .map(Factorization::Dense)
                .map_err(InitialDerivativeFailure::SingularPivot),
            Storage::Band(a) => a
                .factor_with_info()
                .map(Factorization::Band)
                .map_err(InitialDerivativeFailure::SingularPivot),
            Storage::Block(a) => a
                .factor()
                .map(Factorization::Block)
                .map_err(InitialDerivativeFailure::SingularBlock),
            Storage::Sparse(s, v) => s
                .analysis
                .factor(&v)
                .map(Factorization::Sparse)
                .map_err(|_| InitialDerivativeFailure::SingularMass),
            Storage::Discover(_) => unreachable!("discovery collects entries only"),
        }
    }
}

pub trait ImplicitSystem<const N: usize> {
    fn residual(
        &self,
        time: f64,
        y: &[f64; N],
        derivative: &[f64; N],
        purpose: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError>;
    /// Add A(t,y) to the entries already present in the matrix.
    fn add_mass(&self, time: f64, y: &[f64; N], matrix: &mut ImplicitMatrix<N>);
}

/// Add the partial derivative of the residual with respect to y at fixed y'.
pub type ResidualJacobian<'a, const N: usize> =
    dyn Fn(f64, &[f64; N], &[f64; N], &mut ImplicitMatrix<N>) + 'a;

#[derive(Clone)]
struct Equations<'a, const N: usize> {
    layout: Layout,
    system: &'a dyn ImplicitSystem<N>,
    jacobian: Option<&'a ResidualJacobian<'a, N>>,
}

impl<const N: usize> Equations<'_, N> {
    fn residual(
        &self,
        t: f64,
        y: &[f64; N],
        s: &[f64; N],
        purpose: ResidualPurpose,
        calls: &mut usize,
    ) -> Result<[f64; N], SolverError> {
        *calls += 1;
        self.system.residual(t, y, s, purpose).map_err(Into::into)
    }

    fn initial(&self, t: f64, y: &[f64; N]) -> Result<[f64; N], InitialDerivativeFailure> {
        let mut rhs = self
            .system
            .residual(t, y, &[0.; N], ResidualPurpose::Full)
            .map_err(InitialDerivativeFailure::Residual)?;
        let mut matrix = ImplicitMatrix::zero(&self.layout);
        self.system.add_mass(t, y, &mut matrix);
        matrix.factor()?.solve(&mut rhs, 0.);
        Ok(rhs)
    }

    /// DPREPJI forms P = A - h*el0*dr/dy and returns the full residual.
    fn prepare(
        &self,
        state: &mut Stepper<N>,
        weights: &[f64; N],
        derivative: &[f64; N],
        hl: f64,
    ) -> Result<[f64; N], SolverError> {
        let y = state.history[0];
        let t = state.time;
        state.jac_calls += 1;
        let mut p = ImplicitMatrix::zero(&self.layout);
        let rhs = if let Some(jac) = self.jacobian {
            let rhs = self.residual(
                t,
                &y,
                derivative,
                ResidualPurpose::Full,
                &mut state.rhs_calls,
            )?;
            jac(t, &y, derivative, &mut p);
            p.scale(-hl);
            rhs
        } else {
            let base = self.residual(
                t,
                &y,
                derivative,
                ResidualPurpose::Difference,
                &mut state.rhs_calls,
            )?;
            let delta = std::array::from_fn::<_, N, _>(|j| {
                (f64::EPSILON.sqrt() * y[j].abs()).max(0.01 / weights[j])
            });
            self.layout.each_group(N, |group| {
                let mut next = y;
                for &j in group {
                    next[j] += delta[j];
                }
                let shifted = self.residual(
                    t,
                    &next,
                    derivative,
                    ResidualPurpose::Difference,
                    &mut state.rhs_calls,
                )?;
                for &j in group {
                    self.layout.each_row(j, N, |i| {
                        p.add(i, j, (shifted[i] - base[i]) * (-hl / delta[j]));
                    });
                }
                Ok(())
            })?;
            self.residual(
                t,
                &y,
                derivative,
                ResidualPurpose::Full,
                &mut state.rhs_calls,
            )?
        };
        self.system.add_mass(t, &y, &mut p);
        if let Some(s) = &mut state.implicit_stats {
            s.factorizations += 1;
        }
        state.chord = p.factor().ok();
        state.refresh = false;
        state.last_jac = state.steps;
        state.coefficient_ratio = 1.;
        state.convergence_rate = 0.7;
        Ok(rhs)
    }
}

impl<const N: usize> StepProblem<N> for Equations<'_, N> {
    fn correct(
        &self,
        state: &mut Stepper<N>,
        weights: &[f64; N],
        _: f64,
    ) -> Result<Option<([f64; N], f64)>, SolverError> {
        let q = state.order;
        let table = state.method.table();
        let hl = state.h * table.el[q][0];
        let test = table.test[q][1];
        let conit = 0.5 / (q + 2) as f64;
        let predicted = state.history[1].map(|v| v / state.h);
        loop {
            let fresh = state.refresh;
            let mut y = state.history[0];
            let mut derivative = predicted;
            let mut residual = if fresh {
                self.prepare(state, weights, &derivative, hl)?
            } else {
                self.residual(
                    state.time,
                    &y,
                    &derivative,
                    ResidualPurpose::Full,
                    &mut state.rhs_calls,
                )?
            };
            let Some(matrix) = state.chord.as_mut() else {
                return Ok(None);
            };
            let mut correction = [0.; N];
            let mut previous = 0.;
            for m in 0..3 {
                matrix.solve(&mut residual, hl);
                let delta = state.strategy.norm(&residual, weights) * state.h.abs();
                for i in 0..N {
                    correction[i] += residual[i];
                    derivative[i] = correction[i] + predicted[i];
                    y[i] = state.history[0][i] + hl * correction[i];
                }
                if m > 0 {
                    state.convergence_rate = (0.2 * state.convergence_rate).max(delta / previous);
                }
                if delta * (1.5 * state.convergence_rate).min(1.) / (test * conit) <= 1. {
                    let err = if m == 0 {
                        delta
                    } else {
                        state.h.abs() * state.strategy.norm(&correction, weights)
                    };
                    return Ok(Some((correction, err / test)));
                }
                if m == 2 || (m >= 1 && delta > 2. * previous) {
                    break;
                }
                previous = delta;
                match self.residual(
                    state.time,
                    &y,
                    &derivative,
                    ResidualPurpose::Full,
                    &mut state.rhs_calls,
                ) {
                    Ok(next) => residual = next,
                    Err(SolverError::ResidualRetry) if !fresh => break,
                    Err(e) => return Err(e),
                }
            }
            if fresh {
                state.convergence_component =
                    Some(super::largest_error_component(&correction, weights));
                return Ok(None);
            }
            state.refresh = true;
        }
    }
    fn restart(&self, _: f64, _: &[f64; N]) -> [f64; N] {
        unreachable!("DSTODI reduces order without restarting from an explicit derivative")
    }
}

/// DLSODI integration session for a dense or banded mass matrix.
#[derive(Clone)]
pub struct Lsodi<'a, const N: usize> {
    capacity: Option<(usize, usize)>,
    final_residual: Option<[f64; N]>,
    equations: Equations<'a, N>,
    solver: OdeSession<N>,
}
impl<'a, const N: usize> Lsodi<'a, N> {
    /// With an initial derivative, A may be singular if the initial conditions
    /// are consistent. Otherwise DAINVG solves for it. Pass a Jacobian for
    /// MF=11/14/21/24, or None for MF=12/15/22/25.
    pub fn new(
        system: &'a dyn ImplicitSystem<N>,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        start: f64,
        y: [f64; N],
        derivative: Option<[f64; N]>,
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        method: Method,
    ) -> Result<Self, SolverError> {
        let layout = options
            .bandwidth
            .map_or(Layout::Dense, |(l, u)| Layout::Band(l, u));
        Self::initialize(
            layout,
            system,
            jacobian,
            start,
            y,
            derivative,
            first_target,
            rtol,
            atol,
            options,
            method,
            None,
        )
    }

    /// Initialize DLSODI or DLSOIBT with native LRW, LIW and MAXORD before
    /// calling the residual or mass callback. On failure, inspect IWORK(17:18)
    /// and the pivot, block number or IRES reported by the original solver.
    pub fn with_work_arrays(
        driver: FixedImplicitDriver,
        system: &'a dyn ImplicitSystem<N>,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        start: f64,
        y: [f64; N],
        derivative: Option<[f64; N]>,
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        method: Method,
        limits: StepLimits,
        real_words: usize,
        integer_words: usize,
    ) -> Result<Self, SolverError> {
        if N == 0
            || !options.valid_controls::<N>()
            || !limits.min_step.is_finite()
            || limits.min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        let layout = match driver {
            FixedImplicitDriver::Dlsodi => options
                .bandwidth
                .map_or(Layout::Dense, |(l, u)| Layout::Band(l, u)),
            FixedImplicitDriver::Dlsoibt { block_size } => block_layout::<N>(block_size, options)?,
        };
        Self::initialize(
            layout,
            system,
            jacobian,
            start,
            y,
            derivative,
            first_target,
            rtol,
            atol,
            options,
            method,
            Some((limits, real_words, integer_words)),
        )
    }

    fn initialize(
        layout: Layout,
        system: &'a dyn ImplicitSystem<N>,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        start: f64,
        y: [f64; N],
        derivative: Option<[f64; N]>,
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
        method: Method,
        bounds: Option<(StepLimits, usize, usize)>,
    ) -> Result<Self, SolverError> {
        let required = if let Some((limits, real, integer)) = bounds {
            let (required_real, required_integer) = layout
                .work_lengths::<N>((limits.order(method) + 1) * N)
                .ok_or(SolverError::InvalidInput)?;
            if real < required_real || integer < required_integer {
                let short = if real < required_real {
                    WorkArray::Real
                } else {
                    WorkArray::Integer
                };
                return Err(SolverError::FixedWorkArrays {
                    short,
                    required_real,
                    required_integer,
                });
            }
            Some((required_real, required_integer))
        } else {
            None
        };
        let equations = Equations {
            system,
            jacobian,
            layout,
        };
        let mut solver = OdeSession::initialize(
            || match derivative {
                Some(d) if d.iter().all(|v| v.is_finite()) => Ok(d),
                Some(_) => Err(SolverError::InvalidInput),
                None => equations
                    .initial(start, &y)
                    .map_err(|reason| match (required, reason) {
                        (Some((required_real, required_integer)), _) => {
                            SolverError::FixedInitialDerivative {
                                reason,
                                required_real,
                                required_integer,
                            }
                        }
                        (None, InitialDerivativeFailure::Residual(r)) => r.into(),
                        (None, _) => SolverError::SingularMass,
                    }),
            },
            start,
            y,
            first_target,
            rtol,
            atol,
            options,
            Strategy::Implicit(method),
        )?;
        if let Some((limits, _, _)) = bounds {
            solver.set_step_limits(limits)?;
        }
        solver.state.rhs_calls = usize::from(derivative.is_none());
        Ok(Self {
            capacity: bounds.map(|(_, r, i)| (r, i)),
            equations,
            solver,
            final_residual: None,
        })
    }
    /// Continue DLSODI (ISTATE=3) with a new fixed method, Jacobian callback,
    /// dense or banded layout, order cap and step limits.
    pub fn reconfigure_dlsodi(
        &mut self,
        method: Method,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(), SolverError> {
        if !matches!(self.equations.layout, Layout::Dense | Layout::Band(..)) {
            return Err(SolverError::InvalidInput);
        }
        let layout = options
            .bandwidth
            .map_or(Layout::Dense, |(l, u)| Layout::Band(l, u));
        self.change_layout(layout, method, jacobian, options, limits)
    }

    /// Continue DLSOIBT with a new valid block partition of the same equations.
    pub fn reconfigure_dlsoibt(
        &mut self,
        block_size: usize,
        method: Method,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(), SolverError> {
        if !matches!(self.equations.layout, Layout::Block(_)) {
            return Err(SolverError::InvalidInput);
        }
        let layout = block_layout::<N>(block_size, options)?;
        self.change_layout(layout, method, jacobian, options, limits)
    }

    /// Continue DLSODI with the first M components of the accepted history.
    /// Callbacks in the returned session receive only the active equations.
    pub fn reduce_dlsodi<'b, const M: usize>(
        &self,
        system: &'b dyn ImplicitSystem<M>,
        method: Method,
        jacobian: Option<&'b ResidualJacobian<'b, M>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<Lsodi<'b, M>, SolverError> {
        if !matches!(self.equations.layout, Layout::Dense | Layout::Band(..)) {
            return Err(SolverError::InvalidInput);
        }
        let layout = options
            .bandwidth
            .map_or(Layout::Dense, |(l, u)| Layout::Band(l, u));
        self.reduce_layout(layout, system, method, jacobian, options, limits)
    }

    /// Reduce the active DLSOIBT equations while choosing a block partition for the reduced system.
    pub fn reduce_dlsoibt<'b, const M: usize>(
        &self,
        block_size: usize,
        system: &'b dyn ImplicitSystem<M>,
        method: Method,
        jacobian: Option<&'b ResidualJacobian<'b, M>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<Lsodi<'b, M>, SolverError> {
        if !matches!(self.equations.layout, Layout::Block(_)) {
            return Err(SolverError::InvalidInput);
        }
        self.reduce_layout(
            block_layout::<M>(block_size, options)?,
            system,
            method,
            jacobian,
            options,
            limits,
        )
    }

    fn reduce_layout<'b, const M: usize>(
        &self,
        layout: Layout,
        system: &'b dyn ImplicitSystem<M>,
        method: Method,
        jacobian: Option<&'b ResidualJacobian<'b, M>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<Lsodi<'b, M>, SolverError> {
        if M == 0 || M >= N {
            return Err(SolverError::InvalidInput);
        }
        let mut solver = self.solver.reduced_history::<M>(options);
        solver.queue_method_change(Strategy::Implicit(method), options, limits)?;
        layout.check_capacity::<M>(self.capacity, solver.fixed_history_words())?;
        Ok(Lsodi {
            capacity: self.capacity,
            solver,
            equations: Equations {
                system,
                layout,
                jacobian,
            },
            final_residual: None,
        })
    }

    fn change_layout(
        &mut self,
        layout: Layout,
        method: Method,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        options: Options,
        limits: super::StepLimits,
    ) -> Result<(), SolverError> {
        if !options.valid_controls::<N>() {
            return Err(SolverError::InvalidInput);
        }
        layout.check_capacity::<N>(self.capacity, self.solver.history_words_for(method, limits))?;
        self.solver
            .queue_method_change(Strategy::Implicit(method), options, limits)?;
        self.equations.layout = layout;
        self.equations.jacobian = jacobian;
        Ok(())
    }

    /// Native IWORK(17:18) for the current or pending DLSODI/DLSOIBT layout.
    /// Sparse DLSODIS has separate structure-dependent storage requirements.
    pub fn work_lengths(&self) -> Option<(usize, usize)> {
        self.equations
            .layout
            .work_lengths::<N>(self.solver.fixed_history_words())
    }

    /// Set native LRW and LIW bounds for DLSODI or DLSOIBT. Both drivers
    /// reject a short array as illegal input on initialization and ISTATE=3.
    pub fn set_work_lengths(&mut self, real: usize, integer: usize) -> Result<(), SolverError> {
        let needed = self.work_lengths().ok_or(SolverError::InvalidInput)?;
        OdeSession::<N>::require_fixed_capacity((real, integer), needed)?;
        self.capacity = Some((real, integer));
        if self.solver.steps() != 0 {
            self.solver.restart_after_parameter_change();
        }
        Ok(())
    }

    /// Set HMIN and order limits before starting integration.
    pub fn set_step_limits(
        &mut self,
        limits: crate::odepack::StepLimits,
    ) -> Result<(), SolverError> {
        self.equations.layout.check_capacity::<N>(
            self.capacity,
            self.solver.history_words_for(self.solver.method(), limits),
        )?;
        self.solver.set_step_limits(limits)
    }
    /// Change the per-component tolerances for continuation.
    pub fn set_tolerances(&mut self, rtol: [f64; N], atol: [f64; N]) -> Result<(), SolverError> {
        self.solver.set_tolerances(rtol, atol)
    }
    pub fn solver(&self) -> &OdeSession<N> {
        &self.solver
    }
    pub fn advance(&mut self, target: f64, task: Task) -> Result<(f64, [f64; N]), SolverError> {
        self.final_residual = None;
        let result = self.solver.advance_problem(&self.equations, target, task);
        if matches!(result, Err(SolverError::ExcessWork))
            || (matches!(result, Err(SolverError::StepFailed))
                && self.solver.step_failure().is_some())
        {
            let state = &mut self.solver.state;
            let derivative = state.history[1].map(|v| v / state.h);
            self.final_residual = self
                .equations
                .residual(
                    state.time,
                    &state.history[0],
                    &derivative,
                    ResidualPurpose::Full,
                    &mut state.rhs_calls,
                )
                .ok();
        }
        result
    }

    /// Native YDOTI output evaluated at the restored mesh state after an
    /// excess-work or repeated step-test failure, when RES supplies a value.
    pub fn final_residual(&self) -> Option<&[f64; N]> {
        self.final_residual.as_ref()
    }
}

/// DLSOIBT for a block-tridiagonal mass matrix and residual Jacobian. At
/// least four equal-size blocks are required. The first and last block rows
/// can couple to the next two blocks as in the original PA/PB/PC arrays.
pub fn dlsoibt<'a, const N: usize>(
    block_size: usize,
    system: &'a dyn ImplicitSystem<N>,
    jacobian: Option<&'a ResidualJacobian<'a, N>>,
    start: f64,
    y: [f64; N],
    derivative: Option<[f64; N]>,
    first_target: f64,
    rtol: [f64; N],
    atol: [f64; N],
    options: Options,
    method: Method,
) -> Result<Lsodi<'a, N>, SolverError> {
    Lsodi::initialize(
        block_layout::<N>(block_size, options)?,
        system,
        jacobian,
        start,
        y,
        derivative,
        first_target,
        rtol,
        atol,
        options,
        method,
        None,
    )
}

fn block_layout<const N: usize>(
    block_size: usize,
    options: Options,
) -> Result<Layout, SolverError> {
    if block_size == 0
        || !N.is_multiple_of(block_size)
        || N / block_size < 4
        || block_size.checked_mul(N).is_none()
        || options.bandwidth.is_some()
    {
        return Err(SolverError::InvalidInput);
    }
    Ok(Layout::Block(block_size))
}
