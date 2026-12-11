//! DIPREPI / DPREPI form the union of the mass and residual Jacobian patterns.
use super::*;
use crate::odepack::sparse::{MatrixCapacity, PreprocessPhase, SparseAllocation};
use crate::odepack::{InitialDerivativeFailure, SparseWorkspace, StepLimits};

pub enum ImplicitSparseSource<'a, const N: usize> {
    /// MOSS=0, row indices for each mass and Jacobian column.
    Supplied {
        mass: Vec<Vec<usize>>,
        jacobian: Vec<Vec<usize>>,
    },
    /// Match DLSODIS MOSS=1..4. Pass the mass columns for 3 or 4. The
    /// integration corrector selects analytical or residual-difference discovery.
    Driver { mass: Option<Vec<Vec<usize>>> },
    /// Discover the structure from this Jacobian callback. ADDA supplies
    /// the mass pattern when the caller omits it.
    Jacobian {
        mass: Option<Vec<Vec<usize>>>,
        jacobian: &'a ResidualJacobian<'a, N>,
    },
    /// Explicitly discover the Jacobian by perturbing the residual.
    Differences { mass: Option<Vec<Vec<usize>>> },
}

fn collect<const N: usize>(f: impl FnOnce(&mut ImplicitMatrix<N>)) -> Vec<Vec<usize>> {
    let mut m = ImplicitMatrix(Storage::Discover(vec![BTreeMap::new(); N]));
    f(&mut m);
    let Storage::Discover(columns) = m.0 else {
        unreachable!()
    };
    columns
        .into_iter()
        .map(|col| {
            col.into_iter()
                .filter_map(|(i, v)| (v != 0.).then_some(i))
                .collect()
        })
        .collect()
}

fn union_rows(
    j: usize,
    mut rows: Vec<usize>,
    additional: impl IntoIterator<Item = usize>,
    seen: &mut [usize],
    sort: bool,
) -> Result<Vec<usize>, SolverError> {
    for &i in &rows {
        if i >= seen.len() || seen[i] == j {
            return Err(SolverError::InvalidInput);
        }
        seen[i] = j;
    }
    for i in additional {
        if i >= seen.len() {
            return Err(SolverError::InvalidInput);
        }
        if seen[i] != j {
            rows.push(i);
            seen[i] = j;
        }
    }
    if sort {
        rows.sort_unstable();
    }
    Ok(rows)
}

fn union<const N: usize>(
    mass: Vec<Vec<usize>>,
    jac: Vec<Vec<usize>>,
    sort: bool,
) -> Result<SparsePattern, SolverError> {
    if mass.len() != N || jac.len() != N {
        return Err(SolverError::InvalidInput);
    }
    let mut seen = vec![usize::MAX; N];
    let columns = mass
        .into_iter()
        .zip(jac)
        .enumerate()
        .map(|(j, (rows, additional))| union_rows(j, rows, additional, &mut seen, sort))
        .collect::<Result<_, _>>()?;
    SparsePattern::from_columns(columns, false)
}

impl<const N: usize> ImplicitSparseSource<'_, N> {
    pub(in crate::odepack) fn moss(&self, analytic: bool) -> u8 {
        let (supplied_mass, analytic_discovery) = match self {
            Self::Supplied { .. } => return 0,
            Self::Driver { mass } => (mass.is_some(), analytic),
            Self::Jacobian { mass, .. } => (mass.is_some(), true),
            Self::Differences { mass } => (mass.is_some(), false),
        };
        1 + u8::from(!analytic_discovery) + 2 * u8::from(supplied_mass)
    }
    pub(in crate::odepack) fn integer_words(&self) -> usize {
        let columns = |c: &[Vec<usize>]| N + 1 + c.iter().map(Vec::len).sum::<usize>();
        30 + match self {
            Self::Supplied { mass, jacobian } => columns(mass) + columns(jacobian),
            Self::Driver { mass } | Self::Jacobian { mass, .. } | Self::Differences { mass } => {
                mass.as_deref().map_or(0, columns)
            }
        }
    }

    fn pattern(
        self,
        system: &dyn ImplicitSystem<N>,
        time: f64,
        y: [f64; N],
        w: [f64; N],
        integration_jacobian: Option<&ResidualJacobian<'_, N>>,
        mesh_derivative: Option<[f64; N]>,
        capacity: Option<&MatrixCapacity>,
    ) -> Result<SparsePattern, SolverError> {
        let (mass, jac) = match self {
            Self::Supplied { mass, jacobian } => return union::<N>(mass, jacobian, false),
            Self::Driver { mass } => (mass, integration_jacobian),
            Self::Jacobian { mass, jacobian } => (mass, Some(jacobian)),
            Self::Differences { mass } => (mass, None),
        };
        let (mut trial, derivative) = match mesh_derivative {
            Some(s) => (y, s),
            None => (
                std::array::from_fn(|i| {
                    y[i] + (1. + 1. / (i + 2) as f64) * (1. / w[i]).copysign(y[i])
                }),
                std::array::from_fn(|i| 1. + (1. + 1. / (i + 2) as f64) * (1. / w[i])),
            ),
        };
        let purpose = if integration_jacobian.is_some() || jac.is_some() {
            ResidualPurpose::Full
        } else {
            ResidualPurpose::Difference
        };
        if let Some(capacity) = capacity {
            capacity.check_implicit_entries(N, 0)?;
        }
        let work_lengths = capacity.and_then(MatrixCapacity::discovery_work_lengths);
        let residual = |trial: &[f64; N], column| {
            system.residual(time, trial, &derivative, purpose).map_err(
                |reason| match work_lengths {
                    Some((required_real, required_integer)) => {
                        SolverError::SparseDiscoveryResidual {
                            reason,
                            column,
                            required_real,
                            required_integer,
                        }
                    }
                    None => reason.into(),
                },
            )
        };
        let base = residual(&trial, None)?;
        let sort = mass.is_none();
        let mass = mass.unwrap_or_else(|| collect(|m| system.add_mass(time, &trial, m)));
        if let Some(callback) = jac {
            let jacobian = collect(|m| callback(time, &trial, &derivative, m));
            return union::<N>(mass, jacobian, sort);
        }
        if mass.len() != N {
            return Err(SolverError::InvalidInput);
        }
        let mut columns = Vec::with_capacity(N);
        let mut seen = vec![usize::MAX; N];
        let mut entries = 0;
        for (j, rows) in mass.into_iter().enumerate() {
            let saved = trial[j];
            trial[j] += (1. / w[j]).copysign(saved);
            let shifted = residual(&trial, Some(j))?;
            trial[j] = saved;
            let additional = (0..N).filter(|&i| shifted[i] != base[i]);
            let rows = union_rows(j, rows, additional, &mut seen, sort)?;
            entries += rows.len();
            if let Some(capacity) = capacity {
                capacity.check_implicit_entries(N, entries)?;
            }
            columns.push(rows);
        }
        SparsePattern::from_columns(columns, false)
    }
}

/// DLSODIS for sparse linearly implicit systems. The integration Jacobian
/// may be omitted even when an analytic callback is used to find its pattern.
pub fn dlsodis<'a, 's, const N: usize>(
    source: impl Into<SparseAllocation<ImplicitSparseSource<'s, N>>>,
    system: &'a dyn ImplicitSystem<N>,
    jacobian: Option<&'a ResidualJacobian<'a, N>>,
    start: f64,
    y: [f64; N],
    derivative: Option<[f64; N]>,
    target: f64,
    rtol: [f64; N],
    atol: [f64; N],
    options: Options,
    method: Method,
) -> Result<Lsodi<'a, N>, SolverError> {
    if N == 0
        || options.bandwidth.is_some()
        || !start.is_finite()
        || !target.is_finite()
        || target == start
        || !y.iter().all(|v| v.is_finite())
        || rtol.iter().chain(&atol).any(|v| !v.is_finite() || *v < 0.)
    {
        return Err(SolverError::InvalidInput);
    }
    let allocation = source.into();
    let report_initial_failure = derivative.is_none() && allocation.has_packed_arrays();
    let limits = allocation.initial_limits();
    let (source, capacity) = allocation.prepare_implicit(
        N,
        limits.order(method),
        PreprocessPhase::Initial {
            history_order: usize::from(derivative.is_some()),
        },
        jacobian.is_some(),
    )?;
    let w = crate::odepack::session::weights(&y, &rtol, &atol)?;
    let integer_words = source.integer_words();
    let pattern = source.pattern(system, start, y, w, jacobian, None, capacity.as_ref())?;
    if let Some(capacity) = capacity {
        capacity.check_pattern(&pattern)?;
    }
    let (layout, stats) = sparse_layout(pattern, jacobian.is_some(), 0, integer_words);
    let mut session = Lsodi::initialize(
        layout.clone(),
        system,
        jacobian,
        start,
        y,
        derivative,
        target,
        rtol,
        atol,
        options,
        method,
        None,
    )
    .map_err(|error| {
        if !report_initial_failure {
            return error;
        }
        let reason = match error {
            SolverError::ResidualStop => InitialDerivativeFailure::Residual(ResidualError::Stop),
            SolverError::ResidualRetry => InitialDerivativeFailure::Residual(ResidualError::Retry),
            SolverError::SingularMass => InitialDerivativeFailure::SingularMass,
            _ => return error,
        };
        let history_words = (limits.order(method) + 1) * N;
        match layout.sparse_workspace(jacobian.is_some(), history_words) {
            Ok(workspace) => SolverError::SparseInitialDerivative {
                reason,
                workspace: Box::new(workspace),
            },
            // Retain the initiating failure if workspace readback itself fails.
            Err(_) => error,
        }
    })?;
    session.set_step_limits(limits)?;
    session.solver.state.implicit_stats = Some(stats);
    Ok(session)
}

fn sparse_layout(
    pattern: SparsePattern,
    analytic: bool,
    factorizations: usize,
    integer_words: usize,
) -> (Layout, SparseStats) {
    let analysis = pattern.analyze();
    let (lower_nonzeros, upper_nonzeros) = analysis.factor_nonzeros();
    let stats = SparseStats {
        nonzeros: pattern.nonzeros(),
        groups: if analytic { 0 } else { pattern.groups().len() },
        factorizations,
        lower_nonzeros,
        upper_nonzeros,
    };
    let mut offset = 0;
    let positions = pattern
        .columns()
        .iter()
        .map(|rows| {
            rows.iter()
                .map(|&i| {
                    let pos = offset;
                    offset += 1;
                    (i, pos)
                })
                .collect()
        })
        .collect();
    let layout = Layout::Sparse(Arc::new(SparseLayout {
        integer_words,
        pattern,
        analysis,
        positions,
    }));
    (layout, stats)
}

impl<const N: usize> SparseAllocation<ImplicitSparseSource<'_, N>> {
    fn continued_layout(
        self,
        solver: &OdeSession<N>,
        system: &dyn ImplicitSystem<N>,
        jacobian: Option<&ResidualJacobian<'_, N>>,
        factorizations: usize,
        max_order: usize,
    ) -> Result<(Layout, SparseStats), SolverError> {
        let (source, capacity) = self.prepare_implicit(
            solver.history_rows,
            max_order,
            PreprocessPhase::Continued {
                order: solver.order(),
            },
            jacobian.is_some(),
        )?;
        let weights = match &source {
            ImplicitSparseSource::Differences { .. } => solver.mesh_weights()?,
            ImplicitSparseSource::Driver { .. } if jacobian.is_none() => solver.mesh_weights()?,
            _ => [1.; N],
        };
        let integer_words = source.integer_words();
        let pattern = source.pattern(
            system,
            solver.time(),
            solver.state.history[0],
            weights,
            jacobian,
            Some(solver.state.history[1]),
            capacity.as_ref(),
        )?;
        if let Some(capacity) = capacity {
            capacity.check_pattern(&pattern)?;
        }
        Ok(sparse_layout(
            pattern,
            jacobian.is_some(),
            factorizations,
            integer_words,
        ))
    }
}

impl Layout {
    fn sparse_workspace(
        &self,
        analytic: bool,
        history_words: usize,
    ) -> Result<SparseWorkspace, SolverError> {
        let Layout::Sparse(layout) = self else {
            return Err(SolverError::InvalidInput);
        };
        layout.pattern.workspace(
            &layout.analysis,
            analytic,
            layout.integer_words,
            history_words,
        )
    }
}

impl<'a, const N: usize> Lsodi<'a, N> {
    /// Native DLSODIS work lengths, offsets and the two structure arrays for
    /// the current or pending layout following successful preprocessing.
    pub fn dlsodis_workspace(&self) -> Result<SparseWorkspace, SolverError> {
        self.equations.layout.sparse_workspace(
            self.equations.jacobian.is_some(),
            self.solver.fixed_history_words(),
        )
    }

    /// DLSODIS ISTATE=3. Rebuild the union of the mass and residual Jacobian
    /// patterns using the accepted mesh state and its scaled first derivative.
    pub fn reconfigure_dlsodis<'s>(
        &mut self,
        method: Method,
        source: impl Into<SparseAllocation<ImplicitSparseSource<'s, N>>>,
        jacobian: Option<&'a ResidualJacobian<'a, N>>,
        options: Options,
        limits: StepLimits,
    ) -> Result<(), SolverError> {
        let previous = self
            .solver
            .state
            .implicit_stats
            .ok_or(SolverError::InvalidInput)?;
        if self.solver.steps() == 0
            || options.bandwidth.is_some()
            || !options.valid_controls::<N>()
            || !limits.min_step.is_finite()
            || limits.min_step < 0.
        {
            return Err(SolverError::InvalidInput);
        }
        let (layout, stats) = source.into().continued_layout(
            &self.solver,
            self.equations.system,
            jacobian,
            previous.factorizations,
            limits.order(method),
        )?;
        self.change_layout(layout, method, jacobian, options, limits)?;
        self.solver.state.implicit_stats = Some(stats);
        Ok(())
    }

    /// Continue DLSODIS with a reduced sparse system and the retained history
    /// of its first M equations. The original session remains usable.
    pub fn reduce_dlsodis<'b, 's, const M: usize>(
        &self,
        system: &'b dyn ImplicitSystem<M>,
        method: Method,
        source: impl Into<SparseAllocation<ImplicitSparseSource<'s, M>>>,
        jacobian: Option<&'b ResidualJacobian<'b, M>>,
        options: Options,
        limits: StepLimits,
    ) -> Result<Lsodi<'b, M>, SolverError> {
        let previous = self
            .solver
            .state
            .implicit_stats
            .ok_or(SolverError::InvalidInput)?;
        if M == 0 || M >= N || options.bandwidth.is_some() {
            return Err(SolverError::InvalidInput);
        }
        let mut solver = self.solver.reduced_history::<M>(options);
        solver.queue_method_change(Strategy::Implicit(method), options, limits)?;
        let (layout, stats) = source.into().continued_layout(
            &solver,
            system,
            jacobian,
            previous.factorizations,
            limits.order(method),
        )?;
        solver.state.implicit_stats = Some(stats);
        Ok(Lsodi {
            equations: Equations {
                system,
                layout,
                jacobian,
            },
            solver,
            capacity: None,
            final_residual: None,
        })
    }
}

#[cfg(test)]
mod matrix_reference;
