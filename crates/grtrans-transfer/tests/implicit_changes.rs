use grtrans_transfer::odepack::{
    dlsoibt, ImplicitMatrix, ImplicitSystem, Lsodi, Method, Options, ResidualError,
    ResidualJacobian, ResidualPurpose, StepLimits, Task,
};

struct Diagonal(f64);
const N: usize = 8;
impl<const N: usize> ImplicitSystem<N> for Diagonal {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        derivative: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        Ok(std::array::from_fn(|i| {
            let k = (i + 1) as f64;
            -(1. + k * 0.125) * (derivative[i] + self.0 * k * y[i])
        }))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], matrix: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            matrix.add(i, i, 1. + (i + 1) as f64 * 0.125);
        }
    }
}

fn jacobian<const N: usize>(
    sign: f64,
) -> impl Fn(f64, &[f64; N], &[f64; N], &mut ImplicitMatrix<N>) {
    move |_: f64, _: &[f64; N], _: &[f64; N], matrix: &mut ImplicitMatrix<N>| {
        for i in 0..N {
            let k = (i + 1) as f64;
            matrix.add(i, i, -(1. + k * 0.125) * sign * k);
        }
    }
}
#[test]
fn restart_implicit_history_with_new_methods_and_layouts() {
    compare(
        include_str!("../../../reference/fixtures/fortran/implicit_changes.txt"),
        false,
    );
}

#[test]
fn reduce_implicit_system_while_changing_the_method() {
    compare(
        include_str!("../../../reference/fixtures/fortran/implicit_reductions.txt"),
        true,
    );
}
fn compare(data: &str, reduce: bool) {
    let mut rows = data.lines();
    let mut worst = 0_f64;
    for driver in 1..=2 {
        for sign in [-1., 1.] {
            let system = Diagonal(sign);
            let jac = jacobian::<N>(sign);
            let jac_four = jacobian::<4>(sign);
            let mut four: Option<Lsodi<4>> = None;
            let mut session: Option<Lsodi<N>> = None;
            for _ in 0..18 {
                let line = rows.next().unwrap();
                let v: Vec<f64> = line
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(v[..2], [driver as f64, sign]);
                let mf = v[4] as usize;
                let method = if mf < 20 { Method::Adams } else { Method::Bdf };
                let width = v[6] as usize;
                let cap = v[5] as usize;
                let callback = matches!(mf % 10, 1 | 4).then_some(&jac as &ResidualJacobian<N>);
                let options = Options {
                    initial_step: sign * 0.001,
                    max_step: 0.12 / v[2],
                    max_steps: 5000,
                    bandwidth: (driver == 1 && mf % 10 >= 4).then_some((width, width)),
                };
                let limits = StepLimits {
                    min_step: 1e-12,
                    adams_order: cap,
                    bdf_order: cap,
                };
                let target = v[9];
                if v[2] == 1. && v[3] == 1. {
                    let y = std::array::from_fn(|i| 1. / (i + 1) as f64);
                    let derivative = Some(std::array::from_fn(|i| -sign * (i + 1) as f64 * y[i]));
                    let mut new = if driver == 1 {
                        Lsodi::new(
                            &system, callback, 0., y, derivative, target, [1e-8; N], [1e-10; N],
                            options, method,
                        )
                    } else {
                        dlsoibt(
                            width, &system, callback, 0., y, derivative, target, [1e-8; N],
                            [1e-10; N], options, method,
                        )
                    }
                    .unwrap();
                    new.set_step_limits(limits).unwrap();
                    session = Some(new);
                } else if reduce && v[2] >= 2. {
                    let small =
                        matches!(mf % 10, 1 | 4).then_some(&jac_four as &ResidualJacobian<4>);
                    if v[2] == 2. && v[3] == 1. {
                        let s = session.as_ref().unwrap();
                        four = Some(
                            if driver == 1 {
                                s.reduce_dlsodi(&system, method, small, options, limits)
                            } else {
                                s.reduce_dlsoibt(width, &system, method, small, options, limits)
                            }
                            .unwrap(),
                        );
                    } else if v[3] == 1. {
                        let s = four.as_mut().unwrap();
                        if driver == 1 {
                            s.reconfigure_dlsodi(method, small, options, limits)
                        } else {
                            s.reconfigure_dlsoibt(width, method, small, options, limits)
                        }
                        .unwrap();
                    }
                    worst = worst.max(check(four.as_mut().unwrap(), &v, line));
                    continue;
                } else if v[3] == 1. {
                    let s = session.as_mut().unwrap();
                    if driver == 1 {
                        s.reconfigure_dlsodi(method, callback, options, limits)
                    } else {
                        s.reconfigure_dlsoibt(width, method, callback, options, limits)
                    }
                    .unwrap();
                }
                worst = worst.max(check(session.as_mut().unwrap(), &v, line));
            }
        }
    }
    assert!(rows.next().is_none());
    eprintln!("maximum implicit method-change difference {worst:e}");
}

fn check<const D: usize>(s: &mut Lsodi<D>, v: &[f64], line: &str) -> f64 {
    let mut worst = 0_f64;
    let target = v[9];
    assert_eq!(s.work_lengths(), Some((v[26] as usize, v[27] as usize)));
    let task = if v[7] == 4. {
        Task::AtBefore(target)
    } else {
        Task::At
    };
    let (time, y) = s.advance(target, task).unwrap();
    assert_eq!(time, target);
    let solver = s.solver();
    for (actual, &expected) in y
        .into_iter()
        .chain([solver.last_step(), solver.next_step(), solver.time()])
        .zip(v[10..10 + D].iter().chain(&v[18..21]))
    {
        let err = (actual - expected).abs();
        assert!(err < 1e-8, "{line}: {actual} vs {expected}");
        worst = worst.max(err);
    }
    let (rhs, jac) = solver.evaluations();
    assert_eq!(
        [
            solver.steps(),
            rhs,
            jac,
            solver.last_order(),
            solver.order()
        ]
        .map(|n| n as f64),
        v[21..26],
        "{line}"
    );
    worst
}
