//! DIPREPI / DPREPI form the union of the mass and residual Jacobian patterns.
use super::*;

pub enum ImplicitSparseSource<'a, const N: usize> {
    /// MOSS=0, row indices for each mass and Jacobian column.
    Supplied {
        mass: Vec<Vec<usize>>,
        jacobian: Vec<Vec<usize>>,
    },
    /// MOSS=1 or 3. Discover the Jacobian from the callback. Optionally
    /// supply the mass pattern, otherwise ADDA determines it.
    Jacobian {
        mass: Option<Vec<Vec<usize>>>,
        jacobian: &'a ResidualJacobian<'a, N>,
    },
    /// MOSS=2 or 4. Discover the Jacobian by perturbing the residual.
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
    fn pattern(
        self,
        system: &dyn ImplicitSystem<N>,
        time: f64,
        y: [f64; N],
        w: [f64; N],
        analytic: bool,
    ) -> Result<SparsePattern, SolverError> {
        let (mass, jac) = match self {
            Self::Supplied { mass, jacobian } => return union::<N>(mass, jacobian, false),
            Self::Jacobian { mass, jacobian } => (mass, Some(jacobian)),
            Self::Differences { mass } => (mass, None),
        };
        let mut trial =
            std::array::from_fn(|i| y[i] + (1. + 1. / (i + 2) as f64) * (1. / w[i]).copysign(y[i]));
        let derivative = std::array::from_fn(|i| 1. + (1. + 1. / (i + 2) as f64) * (1. / w[i]));
        let purpose = if analytic || jac.is_some() {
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
pub fn dlsodis<'a, const N: usize>(
    source: ImplicitSparseSource<'_, N>,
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
    let w = crate::odepack::session::weights(&y, &rtol, &atol)?;
    let pattern = source.pattern(system, start, y, w, jacobian.is_some())?;
    let analysis = pattern.analyze();
    let (lower_nonzeros, upper_nonzeros) = analysis.factor_nonzeros();
    let stats = SparseStats {
        nonzeros: pattern.nonzeros(),
        groups: if jacobian.is_some() {
            0
        } else {
            pattern.groups().len()
        },
        factorizations: 0,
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
        pattern,
        analysis,
        positions,
    }));
    let mut session = Lsodi::initialize(
        layout, system, jacobian, start, y, derivative, target, rtol, atol, options, method,
    )?;
    session.solver.state.implicit_stats = Some(stats);
    Ok(session)
}
