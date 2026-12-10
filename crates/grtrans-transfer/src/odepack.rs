//! ODEPACK fixed-method, switching, event and linearly implicit drivers.
//! Step and order selection follow DSTODE, DSTODA and DSTODI.
//! See upstream opkdmain.f (driver), opkda1.f (stepper and coefficients),
//! and opkda2.f (LINPACK). Each ray owns its solver state. Camera calls
//! use scalar error tolerances, ITASK=4, and an analytic dense Jacobian.
use std::sync::OnceLock;

mod band;
pub mod blas;
mod block;
mod implicit;
mod krylov;
pub use band::BandMatrix;
pub use implicit::{
    dlsodis, dlsoibt, FixedImplicitDriver, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem,
    Lsodi, ResidualError, ResidualJacobian, ResidualPurpose,
};
pub use krylov::{
    KrylovMethod, KrylovOptions, KrylovStats, KrylovSystem, Lsodkr, Lsodpk, PreconditionerError,
    Preconditioning, SolveSide,
};
mod sparse;
pub use sparse::SparseWorkArray as WorkArray;
pub use sparse::{
    dlsodes, nroc, nsfc, odrv, OrderingError, SparseAllocation, SparseAnalysis, SparseCorrector,
    SparseInputError, SparseLu, SparsePattern, SparsePreprocessStorage, SparseSource, SparseStats,
    SparseStructure, SparseWorkArray, SparseWorkspace, YaleDriver, YaleIndices,
};
mod session;
pub use session::{
    dlsode, InitialDerivativeFailure, Lsoda, Lsodar, OdeSession, Options, RootOutput, SolverError,
    StepFailure, StepLimits, Task,
};

/// Ordinary differential equations with optional analytic Jacobians.
pub trait System<const N: usize> {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N];
    /// Return the analytic Jacobian (JT=1), or use finite differences (JT=2).
    fn jacobian(&self, _t: f64, _y: &[f64; N]) -> Option<[[f64; N]; N]> {
        None
    }
    /// Return one Jacobian column for DLSODES. Implement directly to avoid
    /// allocating a full matrix when using a sparse analytic Jacobian.
    fn sparse_jacobian_column(&self, t: f64, y: &[f64; N], j: usize) -> Option<[f64; N]> {
        self.jacobian(t, y)
            .map(|matrix| std::array::from_fn(|i| matrix[i][j]))
    }
    /// Fill an analytic band Jacobian (JT=4). The default selects grouped finite differences (JT=5).
    fn banded_jacobian(&self, _t: f64, _y: &[f64; N], _jac: &mut BandMatrix) -> bool {
        false
    }
}
impl<const N: usize, F: Fn(f64, &[f64; N]) -> [f64; N]> System<N> for F {
    fn rhs(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        self(t, y)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    Adams,
    Bdf,
}

/// Corrector iteration used by DLSODE. Chord uses a dense or banded
/// Jacobian according to Options::bandwidth and the supplied System.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Iteration {
    Functional,
    Chord,
    Diagonal,
}

#[derive(Clone, Copy, PartialEq)]
enum Strategy {
    Auto,
    Fixed(Method, Iteration),
    Implicit(Method),
    Krylov(Method),
}
impl Strategy {
    fn initial_method(self) -> Method {
        match self {
            Self::Auto => Method::Adams,
            Self::Fixed(m, _) | Self::Implicit(m) | Self::Krylov(m) => m,
        }
    }
    fn norm<const N: usize>(self, y: &[f64; N], weights: &[f64; N]) -> f64 {
        match self {
            Self::Auto => norm(y, weights),
            Self::Fixed(..) | Self::Implicit(_) | Self::Krylov(_) => (y
                .iter()
                .zip(weights)
                .map(|(v, w)| (v * w).powi(2))
                .sum::<f64>()
                / N as f64)
                .sqrt(),
        }
    }
}

impl Method {
    fn max_order(self) -> usize {
        match self {
            Self::Adams => 12,
            Self::Bdf => 5,
        }
    }
    fn table(self) -> &'static Coefficients {
        static TABLE: OnceLock<[Coefficients; 2]> = OnceLock::new();
        &TABLE.get_or_init(coefficient_tables)[usize::from(self == Self::Bdf)]
    }
}

// DCFODE. Index a row by the actual integration order (1..12).
#[derive(Default)]
struct Coefficients {
    el: [[f64; 13]; 13],
    test: [[f64; 3]; 13],
}

fn coefficient_tables() -> [Coefficients; 2] {
    let mut adams = Coefficients::default();
    adams.el[1][0] = 1.0;
    adams.el[1][1] = 1.0;
    adams.test[1][1] = 2.0;
    adams.test[2][0] = 1.0;
    let mut pc = [0.; 13];
    pc[0] = 1.0;
    let mut reciprocal_factorial = 1.0;
    for q in 2..=12 {
        let previous = reciprocal_factorial;
        reciprocal_factorial /= q as f64;
        let m = (q - 1) as f64;
        for i in (1..q).rev() {
            pc[i] = pc[i - 1] + m * pc[i];
        }
        pc[0] *= m;
        let mut integral = pc[0];
        let mut first_moment = pc[0] / 2.0;
        let mut sign = 1.0;
        for i in 1..q {
            sign = -sign;
            integral += sign * pc[i] / (i + 1) as f64;
            first_moment += sign * pc[i] / (i + 2) as f64;
        }
        adams.el[q][0] = integral * previous;
        adams.el[q][1] = 1.0;
        for i in 1..q {
            adams.el[q][i + 1] = previous * pc[i] / (i + 1) as f64;
        }
        let scale = 1.0 / (reciprocal_factorial * first_moment);
        adams.test[q][1] = scale;
        if q < 12 {
            adams.test[q + 1][0] = scale * reciprocal_factorial / (q + 1) as f64;
        }
        adams.test[q - 1][2] = scale;
    }
    let mut bdf = Coefficients::default();
    pc.fill(0.0);
    pc[0] = 1.0;
    reciprocal_factorial = 1.0;
    for q in 1..=5 {
        for i in (1..=q).rev() {
            pc[i] = pc[i - 1] + q as f64 * pc[i];
        }
        pc[0] *= q as f64;
        for i in 0..=q {
            bdf.el[q][i] = pc[i] / pc[1];
        }
        bdf.el[q][1] = 1.0;
        bdf.test[q] = [
            reciprocal_factorial,
            (q + 1) as f64 / bdf.el[q][0],
            (q + 2) as f64 / bdf.el[q][0],
        ];
        reciprocal_factorial /= q as f64;
    }
    [adams, bdf]
}

fn norm<const N: usize>(vector: &[f64; N], weights: &[f64; N]) -> f64 {
    vector
        .iter()
        .zip(weights)
        .map(|(v, w)| v.abs() * w)
        .fold(0.0, f64::max)
}

// DGEFA and DGESL, dense LINPACK pivoting and forward/back substitution.
#[derive(Clone)]
struct Chord {
    lu: Vec<f64>,
    pivot: Vec<usize>,
}

impl Chord {
    fn factor<const N: usize>(matrix: [[f64; N]; N]) -> Option<Self> {
        Self::factor_rows(N, matrix.into_iter().flatten().collect()).ok()
    }
    fn factor_rows(n: usize, mut lu: Vec<f64>) -> Result<Self, usize> {
        let mut singular = None;
        let mut pivot = vec![0; n];
        for k in 0..n {
            let mut p = k;
            for i in k + 1..n {
                if lu[i * n + k].abs() > lu[p * n + k].abs() {
                    p = i;
                }
            }
            pivot[k] = p;
            let diagonal = lu[p * n + k];
            if diagonal == 0. {
                // LINPACK continues and reports the last zero pivot.
                singular = Some(k + 1);
                continue;
            }
            lu.swap(p * n + k, k * n + k);
            let scale = -1. / diagonal;
            for i in k + 1..n {
                lu[i * n + k] *= scale;
            }
            for j in k + 1..n {
                lu.swap(p * n + j, k * n + j);
                let value = lu[k * n + j];
                for i in k + 1..n {
                    lu[i * n + j] += value * lu[i * n + k];
                }
            }
        }
        match singular {
            Some(column) => Err(column),
            None => Ok(Self { lu, pivot }),
        }
    }
    fn solve(&self, b: &mut [f64]) {
        let n = self.pivot.len();
        for k in 0..n - 1 {
            b.swap(k, self.pivot[k]);
            for i in k + 1..n {
                b[i] += b[k] * self.lu[i * n + k];
            }
        }
        for k in (0..n).rev() {
            b[k] /= self.lu[k * n + k];
            for i in 0..k {
                b[i] -= b[k] * self.lu[i * n + k];
            }
        }
    }
}

#[derive(Clone)]
enum Factorization<const N: usize> {
    Dense(Chord),
    Block(block::BlockLu),
    Sparse(SparseLu),
    Band(band::BandLu),
    Diagonal { inverse: [f64; N], previous_hl: f64 },
}
impl<const N: usize> Factorization<N> {
    fn solve(&mut self, b: &mut [f64; N], hl: f64) -> bool {
        match self {
            Self::Dense(lu) => lu.solve(b),
            Self::Band(lu) => lu.solve(b),
            Self::Block(lu) => lu.solve(b),
            Self::Sparse(lu) => return lu.solve(b).is_ok(),
            Self::Diagonal {
                inverse,
                previous_hl,
            } => {
                if hl != *previous_hl {
                    let ratio = hl / *previous_hl;
                    for d in inverse.iter_mut() {
                        let divisor = 1. - ratio * (1. - 1. / *d);
                        if divisor == 0. {
                            return false;
                        }
                        *d = divisor.recip();
                    }
                    *previous_hl = hl;
                }
                for (x, &d) in b.iter_mut().zip(inverse.iter()) {
                    *x *= d;
                }
            }
        }
        true
    }
}

// IMXER chooses the first largest component of ABS(ACOR*EWT).
fn largest_error_component<const N: usize>(correction: &[f64; N], weights: &[f64; N]) -> usize {
    let mut index = 1;
    let mut largest = 0.;
    for (i, (&error, &weight)) in correction.iter().zip(weights).enumerate() {
        let magnitude = (error * weight).abs();
        if magnitude > largest {
            largest = magnitude;
            index = i + 1;
        }
    }
    index
}

// Adams stability limits, indexed by order.
const STABILITY: [f64; 13] = [
    0., 0.5, 0.575, 0.55, 0.45, 0.35, 0.25, 0.20, 0.15, 0.10, 0.075, 0.050, 0.025,
];

#[derive(Clone)]
struct Stepper<const N: usize> {
    strategy: Strategy,
    time: f64,
    h: f64,
    inverse_max_step: f64,
    limits: StepLimits,
    method: Method,
    order: usize,
    // Column j stores h^j/j! times the jth derivative (Nordsieck history).
    history: [[f64; N]; 13],
    steps: usize,
    last_step: f64,
    last_order: usize,
    last_method: Method,
    local_error: [f64; N],
    switch_time: f64,
    rhs_calls: usize,
    jac_calls: usize,
    order_wait: usize,
    switch_count: i32,
    growth_limit: f64,
    chord: Option<Factorization<N>>,
    sparse: Option<Box<sparse::SparseState>>,
    implicit_stats: Option<SparseStats>,
    krylov_stats: Option<KrylovStats>,
    corrector_switch: Option<krylov::CorrectorSwitch>,
    bandwidth: Option<(usize, usize)>,
    refresh: bool,
    last_jac: usize,
    coefficient_ratio: f64,
    convergence_rate: f64,
    pdest: f64,
    pdlast: f64,
    pdnorm: f64,
    stability_limited: bool,
    step_failure: Option<StepFailure>,
    convergence_component: Option<usize>,
}

// The drivers share prediction, step acceptance and order control. DSTODI
// works with derivative corrections, while DSTODE/DSTODA correct the state.
trait StepProblem<const N: usize> {
    fn correct(
        &self,
        state: &mut Stepper<N>,
        weights: &[f64; N],
        predicted_norm: f64,
    ) -> Result<Option<([f64; N], f64)>, SolverError>;
    fn restart(&self, t: f64, y: &[f64; N]) -> [f64; N];
}

struct Explicit<'a, S>(&'a S);
impl<const N: usize, S: System<N>> StepProblem<N> for Explicit<'_, S> {
    fn correct(
        &self,
        state: &mut Stepper<N>,
        weights: &[f64; N],
        predicted_norm: f64,
    ) -> Result<Option<([f64; N], f64)>, SolverError> {
        Ok(state.correct(self.0, weights, predicted_norm))
    }
    fn restart(&self, t: f64, y: &[f64; N]) -> [f64; N] {
        self.0.rhs(t, y)
    }
}

impl<const N: usize> Stepper<N> {
    fn new(
        time: f64,
        h: f64,
        hmax: f64,
        initial: [f64; N],
        rhs: [f64; N],
        bandwidth: Option<(usize, usize)>,
        strategy: Strategy,
    ) -> Self {
        let method = strategy.initial_method();
        let mut history = [[0.0; N]; 13];
        history[0] = initial;
        history[1] = rhs.map(|v| v * h);
        Self {
            time,
            h,
            limits: StepLimits::default(),
            inverse_max_step: if hmax > 0.0 { 1.0 / hmax } else { 0.0 },
            method,
            strategy,
            order: 1,
            history,
            steps: 0,
            last_step: 0.,
            last_order: 0,
            last_method: method,
            local_error: [0.; N],
            switch_time: time,
            rhs_calls: 1,
            jac_calls: 0,
            order_wait: 2,
            switch_count: 20,
            growth_limit: 10000.0,
            chord: None,
            sparse: None,
            implicit_stats: None,
            krylov_stats: None,
            corrector_switch: None,
            bandwidth,
            refresh: matches!(
                strategy,
                Strategy::Fixed(_, Iteration::Chord | Iteration::Diagonal)
                    | Strategy::Implicit(_)
                    | Strategy::Krylov(_)
            ),
            last_jac: 0,
            coefficient_ratio: 0.0,
            convergence_rate: 0.7,
            pdest: 0.0,
            pdlast: 0.0,
            pdnorm: 0.0,
            stability_limited: false,
            step_failure: None,
            convergence_component: None,
        }
    }

    fn set_order(&mut self, q: usize) {
        let table = self.method.table();
        self.coefficient_ratio = self.coefficient_ratio * table.el[q][0] / table.el[self.order][0];
        self.order = q;
    }

    fn rescale_step(&mut self, ratio: f64) {
        self.rescale(ratio.max(self.limits.min_step / self.h.abs()));
    }

    // An external critical-time barrier can require a step below HMIN.
    fn rescale(&mut self, ratio: f64) {
        let mut ratio = ratio.min(self.growth_limit);
        ratio /= (self.h.abs() * self.inverse_max_step * ratio).max(1.0);
        if self.strategy == Strategy::Auto && self.method == Method::Adams {
            let pdh = (self.h.abs() * self.pdlast).max(1e-6);
            self.stability_limited = ratio * pdh * 1.00001 >= STABILITY[self.order];
            if self.stability_limited {
                ratio = STABILITY[self.order] / pdh;
            }
        }
        let mut power = 1.0;
        for column in &mut self.history[1..=self.order] {
            power *= ratio;
            for value in column {
                *value *= power;
            }
        }
        self.h *= ratio;
        self.coefficient_ratio *= ratio;
        self.order_wait = self.order + 1;
    }

    fn predict(&mut self, undo: bool) {
        for first in (0..self.order).rev() {
            for j in first..self.order {
                for i in 0..N {
                    if undo {
                        self.history[j][i] -= self.history[j + 1][i];
                    } else {
                        self.history[j][i] += self.history[j + 1][i];
                    }
                }
            }
        }
    }

    fn prepare_chord(
        &mut self,
        system: &impl System<N>,
        weights: &[f64; N],
        el0: f64,
        rhs: &[f64; N],
    ) -> bool {
        let hl = self.h * el0;
        if let Some(sparse) = self.sparse.as_mut() {
            let norm = self.strategy.norm(rhs, weights);
            self.chord = sparse
                .factor(
                    system,
                    self.time,
                    &self.history[0],
                    rhs,
                    weights,
                    self.h,
                    hl,
                    norm,
                    self.steps,
                    self.coefficient_ratio,
                    &mut self.rhs_calls,
                    &mut self.jac_calls,
                )
                .map(Factorization::Sparse);
        } else {
            self.jac_calls += 1;
            if matches!(self.strategy, Strategy::Fixed(_, Iteration::Diagonal)) {
                // DPREPJ, MITER=3, forms an inverse diagonal approximation.
                let residual: [f64; N] =
                    std::array::from_fn(|i| self.h * rhs[i] - self.history[1][i]);
                let perturbed =
                    std::array::from_fn(|i| self.history[0][i] + (el0 * 0.1) * residual[i]);
                self.rhs_calls += 1;
                let shifted = system.rhs(self.time, &perturbed);
                let mut inverse = [1.; N];
                for i in 0..N {
                    if residual[i].abs() >= f64::EPSILON / weights[i] {
                        let numerator = 0.1 * residual[i];
                        let divisor = numerator - self.h * (shifted[i] - rhs[i]);
                        if divisor == 0. {
                            return false;
                        }
                        inverse[i] = numerator / divisor;
                    }
                }
                self.chord = Some(Factorization::Diagonal {
                    inverse,
                    previous_hl: hl,
                });
            } else if let Some(widths) = self.bandwidth {
                let (lu, pdnorm, calls) = BandMatrix::prepare(
                    system,
                    self.time,
                    &self.history[0],
                    rhs,
                    weights,
                    self.h,
                    hl,
                    widths,
                    self.strategy,
                );
                self.pdnorm = pdnorm;
                self.rhs_calls += calls;
                self.chord = lu.map(Factorization::Band);
            } else {
                self.prepare_dense(system, weights, hl, rhs);
            }
        }
        self.refresh = false;
        self.last_jac = self.steps;
        self.coefficient_ratio = 1.;
        self.convergence_rate = 0.7;
        self.chord.is_some()
    }

    // Keep the dense workspace off the banded solver's stack.
    #[inline(never)]
    fn prepare_dense(
        &mut self,
        system: &impl System<N>,
        weights: &[f64; N],
        hl: f64,
        rhs: &[f64; N],
    ) {
        let y = self.history[0];
        let mut jac = if let Some(j) = system.jacobian(self.time, &y) {
            j.map(|row| row.map(|v| -hl * v))
        } else {
            // DPRJA, MITER=2. Use the accepted component weights when
            // choosing a perturbation even for a nearly zero state.
            let mut r0 =
                1000. * self.h.abs() * f64::EPSILON * (N as f64) * self.strategy.norm(rhs, weights);
            if r0 == 0. {
                r0 = 1.;
            }
            let mut matrix = [[0.; N]; N];
            for j in 0..N {
                let mut perturbed = y;
                let delta = (f64::EPSILON.sqrt() * y[j].abs()).max(r0 / weights[j]);
                perturbed[j] += delta;
                self.rhs_calls += 1;
                let shifted = system.rhs(self.time, &perturbed);
                for i in 0..N {
                    matrix[i][j] = (shifted[i] - rhs[i]) * (-hl / delta);
                }
            }
            matrix
        };
        let mut max = 0.0_f64;
        for (r, row) in jac.iter_mut().enumerate() {
            let mut sum = 0.0;
            for (v, &w) in row.iter_mut().zip(weights) {
                sum += v.abs() / w;
            }
            max = max.max(sum * weights[r]);
            row[r] += 1.0;
        }
        self.pdnorm = max / hl.abs();
        self.chord = Chord::factor(jac).map(Factorization::Dense);
    }

    fn correct(
        &mut self,
        system: &impl System<N>,
        weights: &[f64; N],
        pnorm: f64,
    ) -> Option<([f64; N], f64)> {
        let q = self.order;
        let table = self.method.table();
        let el0 = table.el[q][0];
        let test = table.test[q][1];
        let conit = 0.5 / (q + 2) as f64;
        let functional = match self.strategy {
            Strategy::Auto => self.method == Method::Adams,
            Strategy::Fixed(_, iteration) => iteration == Iteration::Functional,
            Strategy::Implicit(_) | Strategy::Krylov(_) => {
                unreachable!("implicit systems use the residual corrector")
            }
        };
        loop {
            let fresh = !functional && self.refresh;
            self.rhs_calls += 1;
            let mut initial_rhs = Some(system.rhs(self.time, &self.history[0]));
            if fresh && !self.prepare_chord(system, weights, el0, initial_rhs.as_ref().unwrap()) {
                return None;
            }
            let mut y = self.history[0];
            let mut correction = [0.; N];
            let mut previous = 0.0;
            let mut rate = 0.0_f64;
            for m in 0..3 {
                let rhs = initial_rhs.take().unwrap_or_else(|| {
                    self.rhs_calls += 1;
                    system.rhs(self.time, &y)
                });
                let mut change = [0.; N];
                if functional {
                    for i in 0..N {
                        let fitted = self.h * rhs[i] - self.history[1][i];
                        change[i] = fitted - correction[i];
                        correction[i] = fitted;
                    }
                } else {
                    for i in 0..N {
                        change[i] = self.h * rhs[i] - (self.history[1][i] + correction[i]);
                    }
                    if !self.chord.as_mut()?.solve(&mut change, self.h * el0) {
                        break;
                    }
                    for i in 0..N {
                        correction[i] += change[i];
                    }
                }
                let delta = self.strategy.norm(&change, weights);
                let mut converged = if self.strategy == Strategy::Auto {
                    delta <= 100. * pnorm * f64::EPSILON
                } else {
                    if m > 0 {
                        self.convergence_rate = (0.2 * self.convergence_rate).max(delta / previous);
                    }
                    delta * (1.5 * self.convergence_rate).min(1.) / (test * conit) <= 1.
                };
                if self.strategy == Strategy::Auto && !converged && (m > 0 || !functional) {
                    if m > 0 {
                        let ratio = if delta <= 1024.0 * previous {
                            delta / previous
                        } else {
                            1024.0
                        };
                        rate = rate.max(ratio);
                        self.convergence_rate = (0.2 * self.convergence_rate).max(ratio);
                    }
                    converged =
                        delta * (1.5 * self.convergence_rate).min(1.0) / (test * conit) <= 1.0;
                    if converged {
                        self.pdest = self.pdest.max(rate / (self.h * el0).abs());
                        if self.pdest != 0.0 {
                            self.pdlast = self.pdest;
                        }
                    }
                }
                if converged {
                    return Some((
                        correction,
                        if m == 0 {
                            delta / test
                        } else {
                            self.strategy.norm(&correction, weights) / test
                        },
                    ));
                }
                if m == 2 || (m >= 1 && delta > 2.0 * previous) {
                    break;
                }
                previous = delta;
                for i in 0..N {
                    y[i] = self.history[0][i] + el0 * correction[i];
                }
            }
            if functional || (fresh && self.sparse.as_ref().is_none_or(|s| s.current)) {
                self.convergence_component = Some(largest_error_component(&correction, weights));
                return None;
            }
            if let Some(s) = self.sparse.as_mut() {
                s.failure = 1;
            }
            self.refresh = true;
        }
    }

    fn switch_method(&mut self, error: f64, pnorm: f64, weights: &[f64; N]) -> bool {
        self.switch_count -= 1;
        if self.switch_count >= 0 || self.order > 5 {
            return false;
        }
        let q = self.order;
        let other = match self.method {
            Method::Adams => Method::Bdf,
            Method::Bdf => Method::Adams,
        };
        let other_q = q.min(self.limits.order(other));
        let factor = |method: Method, order: usize| {
            method.table().test[order][1] * method.table().el[order][order]
        };
        let estimate =
            |err: f64, order: usize| 1.0 / (1.2 * err.powf(1.0 / (order + 1) as f64) + 0.0000012);
        let constrained = |ratio: f64, pd: f64, order: usize| {
            let bound = if pd * ratio > 0.00001 {
                STABILITY[order] / pd
            } else {
                2.0 * ratio
            };
            ratio.min(bound)
        };
        let other_error = || {
            if other_q < q {
                norm(&self.history[other_q + 1], weights) / factor(other, other_q)
            } else {
                error * (factor(self.method, q) / factor(other, q))
            }
        };
        let ratio = match self.method {
            Method::Adams if error <= 100.0 * pnorm * f64::EPSILON || self.pdest == 0.0 => {
                if !self.stability_limited {
                    return false;
                }
                2.0
            }
            Method::Adams => {
                let adams = constrained(estimate(error, q), self.pdlast * self.h.abs(), q);
                let bdf = estimate(other_error(), other_q);
                if bdf < 5.0 * adams {
                    return false;
                }
                bdf
            }
            Method::Bdf => {
                let dm = other_error();
                let adams = constrained(estimate(dm, other_q), self.pdnorm * self.h.abs(), other_q);
                if adams * 5.0 < 5.0 * estimate(error, q)
                    || adams.max(0.001).powf(1.0 / (other_q + 1) as f64) * dm
                        <= 1000.0 * f64::EPSILON * pnorm
                {
                    return false;
                }
                adams
            }
        };
        self.switch_time = self.time;
        self.method = other;
        self.order = other_q;
        self.switch_count = 20;
        self.pdlast = 0.0;
        self.refresh = true;
        self.rescale_step(ratio);
        self.growth_limit = 10.0;
        true
    }

    fn select_order(
        &mut self,
        correction: &[f64; N],
        error: f64,
        weights: &[f64; N],
        failures: usize,
    ) {
        let q = self.order;
        let limit = self.limits.order(self.method);
        let table = self.method.table();
        let test = table.test[q];
        let mut same = 1.0 / (1.2 * error.powf(1.0 / (q + 1) as f64) + 0.0000012);
        let mut down = if q > 1 {
            let dd = self.strategy.norm(&self.history[q], weights) / test[0];
            1.0 / (1.3 * dd.powf(1.0 / q as f64) + 0.0000013)
        } else {
            0.0
        };
        let implicit = matches!(self.strategy, Strategy::Implicit(_));
        let scale = if implicit { self.h } else { 1. };
        let mut up = if failures == 0 && q < limit {
            let change = std::array::from_fn(|i| correction[i] - self.history[limit][i]);
            let du = scale.abs() * self.strategy.norm(&change, weights) / test[2];
            1.0 / (1.4 * du.powf(1.0 / (q + 2) as f64) + 0.0000014)
        } else {
            0.0
        };
        let pdh = (self.h.abs() * self.pdlast).max(1e-6);
        if self.strategy == Strategy::Auto && self.method == Method::Adams {
            if q < limit {
                up = up.min(STABILITY[q + 1] / pdh);
            }
            same = same.min(STABILITY[q] / pdh);
            if q > 1 {
                down = down.min(STABILITY[q - 1] / pdh);
            }
            self.pdest = 0.0;
        }
        let (order, mut ratio) = if up > same && up > down {
            (q + 1, up)
        } else if down > same {
            (q - 1, down)
        } else {
            (q, same)
        };
        if order > q {
            if ratio < 1.1 {
                self.order_wait = 3;
                return;
            }
            let r = scale * table.el[q][q] / (q + 1) as f64;
            self.history[order] = correction.map(|v| v * r);
        } else {
            if order < q && failures > 0 {
                ratio = ratio.min(1.0);
            }
            let stable = self.strategy != Strategy::Auto
                || self.method == Method::Bdf
                || ratio * pdh * 1.00001 < STABILITY[order];
            if failures == 0 && stable && ratio < 1.1 {
                self.order_wait = 3;
                return;
            }
            if failures >= 2 {
                ratio = ratio.min(if implicit { 0.1 } else { 0.2 });
            }
        }
        self.set_order(order);
        self.rescale_step(ratio);
        if failures == 0 {
            self.growth_limit = 10.0;
        }
    }

    fn step(
        &mut self,
        problem: &impl StepProblem<N>,
        weights: &[f64; N],
    ) -> Result<(), SolverError> {
        self.step_failure = None;
        let start = self.time;
        let mut failures = 0;
        let mut convergence_failures = 0;
        if let Some(s) = &mut self.corrector_switch {
            s.failure = 0;
        }
        if let Some(s) = self.sparse.as_mut() {
            s.failure = 0;
        }
        loop {
            if (self.coefficient_ratio - 1.0).abs() > 0.3 || self.steps >= self.last_jac + 20 {
                self.refresh = true;
            }
            if self.h == 0. || !self.h.is_finite() {
                return Err(SolverError::StepFailed);
            }
            self.time = start + self.h;
            self.predict(false);
            let pnorm = self.strategy.norm(&self.history[0], weights);
            self.convergence_component = None;
            let result = problem.correct(self, weights, pnorm);
            let Ok(Some((correction, error))) = result else {
                self.time = start;
                self.predict(true);
                self.refresh = true;
                if let Some(s) = &mut self.krylov_stats {
                    s.nonlinear_failures += 1;
                }
                if let Some(s) = &mut self.corrector_switch {
                    s.failure = 2;
                }
                if matches!(result, Err(SolverError::Preconditioner)) {
                    return Err(SolverError::Preconditioner);
                }
                if matches!(result, Err(SolverError::ResidualStop)) {
                    return Err(SolverError::ResidualStop);
                }
                self.growth_limit = 2.0;
                convergence_failures += 1;
                if let Some(s) = self.sparse.as_mut() {
                    s.failure = 2;
                }
                if convergence_failures == 10 || self.h.abs() <= self.limits.min_step * 1.00001 {
                    if result.is_ok() {
                        self.step_failure = Some(StepFailure::Convergence {
                            component: self.convergence_component,
                        });
                    }
                    return Err(result.err().unwrap_or(SolverError::StepFailed));
                }
                self.rescale_step(if self.krylov_stats.is_some() {
                    0.5
                } else {
                    0.25
                });
                continue;
            };
            if !error.is_finite() {
                self.time = start;
                self.predict(true);
                return Err(SolverError::StepFailed);
            }
            if error <= 1.0 {
                self.steps += 1;
                if let Some(s) = &mut self.corrector_switch {
                    s.accept_step();
                }
                self.last_step = self.h;
                self.last_method = self.method;
                self.last_order = self.order;
                let q = self.order;
                let table = self.method.table();
                for j in 0..=q {
                    let coefficient = if matches!(self.strategy, Strategy::Implicit(_)) {
                        table.el[q][j] * self.h
                    } else {
                        table.el[q][j]
                    };
                    for i in 0..N {
                        self.history[j][i] += coefficient * correction[i];
                    }
                }
                if self.strategy != Strategy::Auto || !self.switch_method(error, pnorm, weights) {
                    self.order_wait -= 1;
                    if self.order_wait == 0 {
                        self.select_order(&correction, error, weights, 0);
                    } else if self.order_wait == 1 && q < self.limits.order(self.method) {
                        self.history[self.limits.order(self.method)] = correction;
                    }
                }
                // At the successful return, DSTODI scales a derivative correction
                // with the proposed H. Other steppers already correct the state.
                let step_scale = if matches!(self.strategy, Strategy::Implicit(_)) {
                    self.h
                } else {
                    1.
                };
                let error_scale = step_scale / table.test[q][1];
                self.local_error = correction.map(|v| v * error_scale);
                return Ok(());
            }
            self.time = start;
            self.predict(true);
            failures += 1;
            let implicit = matches!(self.strategy, Strategy::Implicit(_));
            let max_failures = if implicit { 7 } else { 10 };
            if self.h.abs() <= self.limits.min_step * 1.00001 || failures == max_failures {
                self.step_failure = Some(StepFailure::ErrorTest {
                    component: largest_error_component(&correction, weights),
                });
                return Err(SolverError::StepFailed);
            }
            self.growth_limit = 2.0;
            if implicit || failures < 3 {
                self.select_order(&correction, error, weights, failures);
            } else {
                self.h *= 0.1_f64.max(self.limits.min_step / self.h.abs());
                self.rhs_calls += 1;
                self.history[1] = problem.restart(start, &self.history[0]).map(|v| v * self.h);
                self.refresh = true;
                self.order_wait = 5;
                self.set_order(1);
            }
        }
    }

    fn interpolate(&self, t: f64) -> [f64; N] {
        let s = (t - self.time) / self.h;
        let mut y = self.history[self.order];
        for j in (0..self.order).rev() {
            for i in 0..N {
                y[i] = self.history[j][i] + s * y[i];
            }
        }
        y
    }
}

/// ODEPACK ITASK=4 with scalar tolerances and a user-provided dense Jacobian.
/// Output times increase from the far end of a ray towards the observer.
pub(super) fn solve<const N: usize>(
    system: &impl System<N>,
    times: &[f64],
    output: &mut [[f64; N]],
    atol: f64,
    rtol: f64,
    hmax: f64,
    max_steps: usize,
) -> (bool, [usize; 4]) {
    let options = Options {
        max_step: hmax,
        max_steps,
        ..Options::default()
    };
    let Ok(mut session) = Lsoda::new(
        system, times[0], output[0], times[1], [rtol; N], [atol; N], options,
    ) else {
        return (false, [0; 4]);
    };
    let end = times[times.len() - 1];
    let mut success = true;
    for (i, &target) in times.iter().enumerate().skip(1) {
        let Ok((_, y)) = session.advance(system, target, Task::AtBefore(end)) else {
            success = false;
            break;
        };
        output[i] = y;
    }
    let (rhs, jac) = session.evaluations();
    let method = if session.last_method() == Method::Adams {
        1
    } else {
        2
    };
    (success, [rhs, jac, method, session.steps()])
}
