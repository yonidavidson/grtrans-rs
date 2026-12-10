use grtrans_transfer::odepack::{
    FixedImplicitDriver, ImplicitMatrix, ImplicitSystem, InitialDerivativeFailure, Lsodi, Method,
    Options, ResidualError, ResidualJacobian, ResidualPurpose, SolverError, StepLimits, Task,
    WorkArray,
};
use std::cell::Cell;

struct Problem {
    scenario: i32,
    edge: usize,
    residuals: Cell<usize>,
    masses: Cell<usize>,
}

impl<const N: usize> ImplicitSystem<N> for Problem {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        purpose: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        self.residuals.set(self.residuals.get() + 1);
        if self.scenario != 0 {
            assert_eq!(purpose, ResidualPurpose::Full);
            assert_eq!(s, &[0.; N]);
            assert_eq!(*y, std::array::from_fn(|i| (i + 1) as f64));
        }
        match self.scenario {
            6 => Err(ResidualError::Stop),
            7 => Err(ResidualError::Retry),
            _ => Ok(std::array::from_fn(|i| -y[i] - s[i])),
        }
    }

    fn add_mass(&self, _: f64, _: &[f64; N], matrix: &mut ImplicitMatrix<N>) {
        self.masses.set(self.masses.get() + 1);
        for i in 0..N {
            let zero = match self.scenario {
                1 => i == 0,
                2 => i + 1 == N / 2,
                3 => i + 1 == N,
                4 => i == 1 || i + 2 == N,
                _ => false,
            };
            if !zero {
                matrix.add(i, i, 1.);
            }
        }
        if self.scenario == 5 {
            matrix.add(self.edge - 1, self.edge, 1.);
            matrix.add(self.edge, self.edge - 1, 1.);
        }
    }
}

fn unexpected_jac<const N: usize>(_: f64, _: &[f64; N], _: &[f64; N], _: &mut ImplicitMatrix<N>) {
    panic!("Jacobian requested before the initial derivative")
}

fn configuration<const N: usize>(layout: usize) -> (FixedImplicitDriver, Options, usize) {
    let mut options = Options::default();
    match layout {
        1..=3 => {
            options.bandwidth = match layout {
                2 => Some((1, 1)),
                3 => Some((2, 1)),
                _ => None,
            };
            (FixedImplicitDriver::Dlsodi, options, N / 2)
        }
        4..=6 => {
            let block_size = layout - 3;
            (
                FixedImplicitDriver::Dlsoibt { block_size },
                options,
                block_size,
            )
        }
        _ => unreachable!(),
    }
}

fn compare<const N: usize>(row: &[i32]) {
    let layout = row[1] as usize;
    let (driver, options, edge) = configuration::<N>(layout);
    let mf = row[2];
    let order = row[3] as usize;
    let method = if mf / 10 == 1 {
        Method::Adams
    } else {
        Method::Bdf
    };
    let jac = matches!(mf % 10, 1 | 4).then_some(&unexpected_jac::<N> as &ResidualJacobian<'_, N>);
    let problem = Problem {
        scenario: row[4],
        edge,
        residuals: Cell::new(0),
        masses: Cell::new(0),
    };
    let limits = StepLimits {
        adams_order: order,
        bdf_order: order,
        ..StepLimits::default()
    };
    let (required_real, required_integer) = (row[7] as usize, row[8] as usize);
    let (real, integer) = match row[5] {
        0 => (1024, 128),
        1 => (required_real, required_integer),
        2 => (required_real - 1, required_integer),
        3 => (required_real, required_integer - 1),
        _ => unreachable!(),
    };
    let error = Lsodi::with_work_arrays(
        driver,
        &problem,
        jac,
        0.,
        std::array::from_fn(|i| (i + 1) as f64),
        None,
        0.25,
        [1e-6; N],
        [1e-8; N],
        options,
        method,
        limits,
        real,
        integer,
    )
    .err()
    .expect("native case failed");
    let expected = match row[6] {
        -3 => SolverError::FixedWorkArrays {
            short: if row[5] == 2 {
                WorkArray::Real
            } else {
                WorkArray::Integer
            },
            required_real,
            required_integer,
        },
        -8 => {
            let reason = match row[9] {
                2 => InitialDerivativeFailure::Residual(ResidualError::Stop),
                3 => InitialDerivativeFailure::Residual(ResidualError::Retry),
                i if i < 0 && layout >= 4 => InitialDerivativeFailure::SingularBlock((-i) as usize),
                i if i < 0 => InitialDerivativeFailure::SingularPivot((-i) as usize),
                _ => unreachable!(),
            };
            SolverError::FixedInitialDerivative {
                reason,
                required_real,
                required_integer,
            }
        }
        _ => unreachable!(),
    };
    assert_eq!(error, expected, "{row:?}");
    assert_eq!(
        [problem.residuals.get() as i32, problem.masses.get() as i32],
        row[10..],
        "{row:?}"
    );
}

#[test]
fn failed_initial_derivatives_and_storage_match_native_drivers() {
    let mut count = 0;
    for line in
        include_str!("../../../reference/fixtures/fortran/implicit_initial_mass.txt").lines()
    {
        let row: Vec<i32> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        match row[0] {
            8 => compare::<8>(&row),
            12 => compare::<12>(&row),
            _ => unreachable!(),
        }
        count += 1;
    }
    assert_eq!(count, 2464);
}

#[test]
fn bounded_sessions_continue_with_the_requested_order_and_workspace() {
    let problem = Problem {
        scenario: 0,
        edge: 1,
        residuals: Cell::new(0),
        masses: Cell::new(0),
    };
    for driver in [
        FixedImplicitDriver::Dlsodi,
        FixedImplicitDriver::Dlsoibt { block_size: 2 },
    ] {
        for derivative in [None, Some([-1.; 8])] {
            let real = match driver {
                FixedImplicitDriver::Dlsodi => 134,
                FixedImplicitDriver::Dlsoibt { .. } => 118,
            };
            let limits = StepLimits {
                bdf_order: 2,
                ..StepLimits::default()
            };
            let mut session = Lsodi::with_work_arrays(
                driver,
                &problem,
                None,
                0.,
                [1.; 8],
                derivative,
                0.05,
                [1e-7; 8],
                [1e-9; 8],
                Options::default(),
                Method::Bdf,
                limits,
                real,
                28,
            )
            .unwrap();
            assert_eq!(session.work_lengths(), Some((real, 28)));
            assert_eq!(
                session.set_step_limits(StepLimits::default()),
                Err(SolverError::InvalidInput)
            );
            let (_, y) = session.advance(0.05, Task::At).unwrap();
            assert!(y.iter().all(|&v| (v - (-0.05f64).exp()).abs() < 1e-6));
        }
    }
}

struct InitialSlope<const N: usize> {
    edge: usize,
    predicted: Cell<Option<[f64; N]>>,
}
impl<const N: usize> ImplicitSystem<N> for InitialSlope<N> {
    fn residual(
        &self,
        time: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        if time == 0. {
            assert_eq!(s, &[0.; N]);
            Ok(y.map(|v| -v))
        } else {
            self.predicted.set(Some(*s));
            Err(ResidualError::Stop)
        }
    }
    fn add_mass(&self, _: f64, _: &[f64; N], matrix: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            matrix.add(i, i, 2. + (i + 1) as f64 / 8.);
        }
        matrix.add(self.edge - 1, self.edge, 1.);
        matrix.add(self.edge, self.edge - 1, 1.);
    }
}

fn compare_solution<const N: usize>(layout: usize, expected: &[f64]) -> f64 {
    let (driver, mut options, edge) = configuration::<N>(layout);
    let problem = InitialSlope {
        edge,
        predicted: Cell::new(None),
    };
    // A binary-exact H0 lets the first residual observe the initial mass solve
    // before a corrector update or an interpolating output changes the slope.
    options.initial_step = 1. / 1024.;
    let jac = &unexpected_jac::<N> as &ResidualJacobian<'_, N>;
    let mut session = Lsodi::with_work_arrays(
        driver,
        &problem,
        Some(jac),
        0.,
        std::array::from_fn(|i| (i + 1) as f64),
        None,
        0.25,
        [1e-6; N],
        [1e-8; N],
        options,
        Method::Bdf,
        StepLimits::default(),
        1024,
        128,
    )
    .unwrap();
    assert!(matches!(
        session.advance(0.25, Task::Step),
        Err(SolverError::ResidualStop)
    ));
    let actual = problem.predicted.get().unwrap();
    assert_eq!(expected.len(), N);
    actual
        .into_iter()
        .zip(expected)
        .map(|(a, &e)| (a - e).abs())
        .fold(0., f64::max)
}

#[test]
fn computed_initial_derivative_matches_dainvg_and_daigbt() {
    let mut components = 0;
    let mut worst: f64 = 0.;
    for line in
        include_str!("../../../reference/fixtures/fortran/implicit_initial_solutions.txt").lines()
    {
        let mut fields = line.split_whitespace();
        let n: usize = fields.next().unwrap().parse().unwrap();
        let layout: usize = fields.next().unwrap().parse().unwrap();
        let expected: Vec<f64> = fields.map(|v| v.parse().unwrap()).collect();
        let error = match n {
            8 => compare_solution::<8>(layout, &expected),
            12 => compare_solution::<12>(layout, &expected),
            _ => unreachable!(),
        };
        worst = worst.max(error);
        components += n;
    }
    eprintln!("Compared {components} initial derivatives, maximum absolute error {worst:.3e}");
    assert_eq!(components, 112);
    assert!(worst < 2e-14);
}
