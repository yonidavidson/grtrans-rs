//! DIPREPI / DPREPI form the union of the mass and residual Jacobian patterns.
use super::*;
use crate::odepack::sparse::{MatrixCapacity, PreprocessPhase, SparseAllocation, SparseCorrector};
use crate::odepack::StepLimits;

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

fn union<const N: usize>(
    mass: Vec<Vec<usize>>,
    jac: Vec<Vec<usize>>,
    sort: bool,
) -> Result<SparsePattern, SolverError> {
    if mass.len() != N || jac.len() != N {
        return Err(SolverError::InvalidInput);
    }
    let mut columns = Vec::with_capacity(N);
    let mut seen = vec![usize::MAX; N];
    for (j, (mut rows, additional)) in mass.into_iter().zip(jac).enumerate() {
        for &i in &rows {
            if i >= N || seen[i] == j {
                return Err(SolverError::InvalidInput);
            }
            seen[i] = j;
        }
        for i in additional {
            if i >= N {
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
        columns.push(rows);
    }
    SparsePattern::from_columns(columns, false)
}

impl<const N: usize> ImplicitSparseSource<'_, N> {
    fn moss(&self, analytic: bool) -> u8 {
        let (supplied_mass, analytic_discovery) = match self {
            Self::Supplied { .. } => return 0,
            Self::Driver { mass } => (mass.is_some(), analytic),
            Self::Jacobian { mass, .. } => (mass.is_some(), true),
            Self::Differences { mass } => (mass.is_some(), false),
        };
        1 + u8::from(!analytic_discovery) + 2 * u8::from(supplied_mass)
    }
    fn integer_words(&self) -> usize {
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
        let base = system.residual(time, &trial, &derivative, purpose)?;
        let sort = mass.is_none();
        let mass = mass.unwrap_or_else(|| collect(|m| system.add_mass(time, &trial, m)));
        let jacobian = if let Some(callback) = jac {
            collect(|m| callback(time, &trial, &derivative, m))
        } else {
            let mut columns = Vec::with_capacity(N);
            for j in 0..N {
                let saved = trial[j];
                trial[j] += (1. / w[j]).copysign(saved);
                let shifted = system.residual(time, &trial, &derivative, purpose)?;
                trial[j] = saved;
                columns.push((0..N).filter(|&i| shifted[i] != base[i]).collect());
            }
            columns
        };
        union::<N>(mass, jacobian, sort)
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
    let (source, real_words, limits) = source.into().initial();
    let capacity = MatrixCapacity::check_initial_size(
        real_words,
        N,
        N,
        limits.order(method),
        PreprocessPhase::Initial {
            history_order: usize::from(derivative.is_some()),
        },
        sparse_corrector(jacobian.is_some()),
        source.moss(jacobian.is_some()),
        true,
    )?;
    let w = crate::odepack::session::weights(&y, &rtol, &atol)?;
    let integer_words = source.integer_words();
    let pattern = source.pattern(system, start, y, w, jacobian, None)?;
    if let Some(capacity) = capacity {
        capacity.check_pattern(&pattern)?;
    }
    let (layout, stats) = sparse_layout(pattern, jacobian.is_some(), 0, integer_words);
    let mut session = Lsodi::initialize(
        layout, system, jacobian, start, y, derivative, target, rtol, atol, options, method,
    )?;
    session.set_step_limits(limits)?;
    session.solver.state.implicit_stats = Some(stats);
    Ok(session)
}

fn sparse_corrector(analytic: bool) -> SparseCorrector {
    if analytic {
        SparseCorrector::Analytic
    } else {
        SparseCorrector::Numerical
    }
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

impl<const N: usize> ImplicitSparseSource<'_, N> {
    fn continued_layout(
        self,
        solver: &OdeSession<N>,
        system: &dyn ImplicitSystem<N>,
        jacobian: Option<&ResidualJacobian<'_, N>>,
        factorizations: usize,
        real_words: Option<usize>,
        max_order: usize,
    ) -> Result<(Layout, SparseStats), SolverError> {
        let capacity = MatrixCapacity::check_initial_size(
            real_words,
            N,
            solver.history_rows,
            max_order,
            PreprocessPhase::Continued {
                order: solver.order(),
            },
            sparse_corrector(jacobian.is_some()),
            self.moss(jacobian.is_some()),
            true,
        )?;
        let weights = match &self {
            Self::Differences { .. } => solver.mesh_weights()?,
            Self::Driver { .. } if jacobian.is_none() => solver.mesh_weights()?,
            _ => [1.; N],
        };
        let integer_words = self.integer_words();
        let pattern = self.pattern(
            system,
            solver.time(),
            solver.state.history[0],
            weights,
            jacobian,
            Some(solver.state.history[1]),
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

impl<'a, const N: usize> Lsodi<'a, N> {
    /// Native DLSODIS work lengths, offsets and the two structure arrays for
    /// the current or pending layout following successful preprocessing.
    pub fn dlsodis_workspace(&self) -> Result<crate::odepack::SparseWorkspace, SolverError> {
        let Layout::Sparse(layout) = &self.equations.layout else {
            return Err(SolverError::InvalidInput);
        };
        layout.pattern.workspace(
            &layout.analysis,
            self.equations.jacobian.is_some(),
            layout.integer_words,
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
        let (source, real_words) = source.into().change()?;
        let (layout, stats) = source.continued_layout(
            &self.solver,
            self.equations.system,
            jacobian,
            previous.factorizations,
            real_words,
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
        let (source, real_words) = source.into().change()?;
        let (layout, stats) = source.continued_layout(
            &solver,
            system,
            jacobian,
            previous.factorizations,
            real_words,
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
