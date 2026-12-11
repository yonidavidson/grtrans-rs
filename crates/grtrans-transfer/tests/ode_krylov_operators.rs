use grtrans_transfer::odepack::{
    KrylovMatrix, KrylovMethod, KrylovOptions, KrylovSystem, PreconditionerError, Preconditioning,
    SolveSide, System,
};
use std::cell::{Cell, RefCell};

#[derive(Default)]
struct Problem {
    failure: Cell<i32>,
    rhs: Cell<usize>,
    sides: RefCell<Vec<i32>>,
    setup: Cell<Option<i32>>,
}
impl Problem {
    fn status(&self) -> Result<(), PreconditionerError> {
        match self.failure.get() {
            0 => Ok(()),
            -1 => Err(PreconditionerError::Fatal),
            1 => Err(PreconditionerError::Retry),
            _ => unreachable!(),
        }
    }
    fn record(&self, mode: i32, t: f64, w: &[f64; 4], hl: f64) -> Result<(), PreconditionerError> {
        assert_eq!((t, *w, hl), (0.375, [3., 5., 7., 11.], 0.125));
        self.setup.set(Some(mode));
        self.status()
    }
}
impl System<4> for Problem {
    fn rhs(&self, t: f64, y: &[f64; 4]) -> [f64; 4] {
        self.rhs.set(self.rhs.get() + 1);
        std::array::from_fn(|i| {
            let mut f = t * 0.25 - (i + 1) as f64 * y[i];
            if i > 0 {
                f += 0.125 * y[i - 1];
            }
            if i < 3 {
                f += 0.125 * y[i + 1];
            }
            f
        })
    }
}
impl KrylovSystem<4> for Problem {
    fn setup(
        &self,
        t: f64,
        _: &[f64; 4],
        w: &[f64; 4],
        _: &[f64; 4],
        hl: f64,
    ) -> Result<(), PreconditionerError> {
        self.record(0, t, w, hl)
    }
    fn setup_with_reuse(
        &self,
        t: f64,
        _: &[f64; 4],
        w: &[f64; 4],
        _: &[f64; 4],
        hl: f64,
        reuse: bool,
    ) -> Result<(), PreconditionerError> {
        self.record(if reuse { 1 } else { -1 }, t, w, hl)
    }
    fn precondition(
        &self,
        _: f64,
        _: &[f64; 4],
        _: &[f64; 4],
        hl: f64,
        side: SolveSide,
        b: &mut [f64; 4],
    ) -> Result<(), PreconditionerError> {
        let lr = match side {
            SolveSide::Direct => 0,
            SolveSide::Left => 1,
            SolveSide::Right => 2,
            SolveSide::Combined => 3,
        };
        self.sides.borrow_mut().push(lr);
        self.status()?;
        for (i, v) in b.iter_mut().enumerate() {
            *v /= 1. + (lr + 1) as f64 * (i + 1) as f64 * hl.abs();
        }
        Ok(())
    }
}
fn side(i: i32) -> Preconditioning {
    [
        Preconditioning::None,
        Preconditioning::Left,
        Preconditioning::Right,
        Preconditioning::Both,
    ][i as usize]
}
fn compare(value: [f64; 4], line: &str, case: &str) {
    let expected: Vec<f64> = line
        .split_whitespace()
        .skip(1)
        .map(|v| v.parse().unwrap())
        .collect();
    assert_eq!(expected.len(), 4);
    for (v, r) in value.into_iter().zip(expected) {
        assert!(
            (v - r).abs() <= 5e-13 * r.abs().max(1.),
            "{case}: {v} vs {r}"
        );
    }
}
fn signed_status<T>(r: &Result<T, PreconditionerError>) -> i32 {
    match r {
        Ok(_) => 0,
        Err(PreconditionerError::Fatal) => -1,
        Err(PreconditionerError::Retry) => 1,
    }
}

#[test]
fn native_krylov_products_setups_and_iterative_corrections() {
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_krylov_operators.txt");
    let problem = Problem::default();
    let y = [1., -0.5, 0.25, 0.75];
    let f = problem.rhs(0.375, &y);
    let matrix = KrylovMatrix::new(&problem, 0.375, &y, &f, &[3., 5., 7., 11.], 0.125).unwrap();
    let vector = [0.5, -0.25, 0.125, 0.375];
    let ints = |s: &str| {
        s.split_whitespace()
            .skip(1)
            .map(|v| v.parse::<i32>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut lines = fixture.lines();
    while let Some(case) = lines.next() {
        let kind = case.split_whitespace().next().unwrap();
        problem.rhs.set(0);
        problem.sides.borrow_mut().clear();
        match kind {
            "solve" => {
                let delta: f64 = case.split_whitespace().last().unwrap().parse().unwrap();
                let fields = case
                    .split_whitespace()
                    .skip(1)
                    .take(8)
                    .map(|s| s.parse::<i32>().unwrap())
                    .collect::<Vec<_>>();
                let [method, s, scenario, max, window, m, fail, status] = fields[..] else {
                    panic!("invalid solve case")
                };
                let iteration = match method {
                    1 => KrylovMethod::Iom,
                    2 => KrylovMethod::Gmres,
                    3 => KrylovMethod::Cg,
                    4 => KrylovMethod::ScaledCg,
                    9 => KrylovMethod::User,
                    _ => unreachable!(),
                };
                let mut b = [0.75, -0.5, 0.375, 1.25];
                if scenario == 4 {
                    b = b.map(|v| v * 100.);
                }
                problem.failure.set(fail);
                let options = KrylovOptions {
                    iteration,
                    preconditioning: side(s),
                    max_dimension: max as usize,
                    orthogonalization_window: window as usize,
                    ..Default::default()
                };
                let result = matrix.solve(b, options, delta, m as usize).unwrap();
                assert_eq!(signed_status(&result.correction), status, "{case}");
                let st = result.statistics;
                assert_eq!(
                    [
                        result.rhs_evaluations,
                        st.nonlinear_iterations,
                        st.linear_iterations,
                        st.preconditioner_solves,
                        st.linear_failures
                    ]
                    .map(|i| i as i32)
                    .as_slice(),
                    ints(lines.next().unwrap()),
                    "{case}"
                );
                assert_eq!(problem.rhs.get(), result.rhs_evaluations);
                assert_eq!(
                    *problem.sides.borrow(),
                    ints(lines.next().unwrap()),
                    "{case}"
                );
                if let Ok(x) = result.correction {
                    compare(x, lines.next().unwrap(), case);
                }
                let flag = ints(lines.next().unwrap())[0];
                assert_eq!(
                    status,
                    match flag {
                        -1 => -1,
                        0 | 1 => 0,
                        2 | 3 => 1,
                        _ => unreachable!(),
                    }
                );
                assert_eq!(st.linear_failures, usize::from(flag != 0));
            }
            "atv" => {
                let fields = ints(case);
                let [s, fail, flag, calls, ps] = fields[..] else {
                    panic!("invalid product")
                };
                problem.failure.set(fail);
                let result = matrix.scaled_product(&vector, side(s));
                assert_eq!(signed_status(&result), flag);
                assert_eq!(
                    (problem.rhs.get(), problem.sides.borrow().len()),
                    (calls as usize, ps as usize)
                );
                if let Ok(x) = result {
                    compare(x, lines.next().unwrap(), case);
                }
            }
            "atp" => compare(matrix.product(&vector).unwrap(), case, "DATP"),
            "setup" => {
                let fields = ints(case);
                let [mode, fail, ier, jcur, nje, jok] = fields[..] else {
                    panic!("invalid setup")
                };
                problem.failure.set(fail);
                problem.setup.set(None);
                let reuse = (mode != 0).then_some(mode == 1);
                let result = matrix.setup(reuse);
                assert_eq!(signed_status(&result), ier);
                assert_eq!(problem.setup.get(), Some(jok));
                assert_eq!(nje, 1);
                assert_eq!(jcur, i32::from(reuse != Some(true)));
            }
            _ => panic!("{case}"),
        }
    }
}

#[test]
fn invalid_matrix_inputs_do_not_evaluate_callbacks() {
    let problem = Problem::default();
    let v = [1.; 4];
    assert!(KrylovMatrix::new(&problem, 0., &v, &v, &[0.; 4], 1.).is_err());
    let matrix = KrylovMatrix::new(&problem, 0., &v, &v, &v, 1.).unwrap();
    assert!(matrix.solve(v, KrylovOptions::default(), -1., 0).is_err());
    assert_eq!(matrix.product(&[0.; 4]), Err(PreconditionerError::Retry));
    assert_eq!(
        matrix.product(&[f64::NAN; 4]),
        Err(PreconditionerError::Fatal)
    );
    assert_eq!(
        matrix.scaled_product(&[f64::INFINITY; 4], Preconditioning::Left),
        Err(PreconditionerError::Fatal)
    );
    assert_eq!(problem.rhs.get(), 0);
    assert!(problem.sides.borrow().is_empty());
}
