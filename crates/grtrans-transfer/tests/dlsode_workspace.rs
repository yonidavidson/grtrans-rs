use grtrans_transfer::odepack::{
    dlsode, BandMatrix, Iteration, Method, Options, SolverError, StepLimits, System, Task,
};

struct Diagonal(usize);

impl System<4> for Diagonal {
    fn rhs(&self, _: f64, y: &[f64; 4]) -> [f64; 4] {
        std::array::from_fn(|i| -((i + 1) as f64) * y[i])
    }
    fn jacobian(&self, _: f64, _: &[f64; 4]) -> Option<[[f64; 4]; 4]> {
        (self.0 == 1).then(|| {
            std::array::from_fn(|i| {
                std::array::from_fn(|j| if i == j { -((i + 1) as f64) } else { 0. })
            })
        })
    }
    fn banded_jacobian(&self, _: f64, _: &[f64; 4], matrix: &mut BandMatrix) -> bool {
        if self.0 != 4 {
            return false;
        }
        for i in 0..4 {
            matrix.set(i, i, -((i + 1) as f64));
        }
        true
    }
}

#[test]
fn native_fixed_method_capacity_boundaries() {
    let fixture = include_str!("../../../reference/fixtures/fortran/dlsode_workspace.txt");
    let mut session = None;
    let mut last_output = (0.0, [1.; 4]);
    let mut worst = 0_f64;
    let mut rejected = 0;
    let limits = StepLimits {
        adams_order: 3,
        bdf_order: 3,
        ..Default::default()
    };
    assert_eq!(fixture.lines().count(), 120);
    for row in fixture.lines() {
        let v: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        let mf = v[0] as usize;
        let it = mf % 10;
        let flags = Diagonal(it);
        let method = if mf < 20 { Method::Adams } else { Method::Bdf };
        let iteration = match it {
            0 => Iteration::Functional,
            3 => Iteration::Diagonal,
            _ => Iteration::Chord,
        };
        let options = Options {
            initial_step: 0.01,
            bandwidth: (it >= 4).then_some((1, 1)),
            ..Default::default()
        };
        if v[2] == 1. {
            let mut solver = dlsode(
                &flags, 0., [1.; 4], 0.2, [1e-8; 4], [1e-10; 4], options, method, iteration,
            )
            .unwrap();
            solver.set_step_limits(limits).unwrap();
            session = Some(solver);
            last_output = (0., [1.; 4]);
        }
        let s = session.as_mut().unwrap();
        assert_eq!(
            s.dlsode_work_lengths(),
            Some((v[12] as usize, v[13] as usize))
        );
        let result = s.set_dlsode_work_lengths(v[3] as usize, v[4] as usize);
        if v[5] == -3. {
            assert_eq!(result, Err(SolverError::InvalidInput));
            rejected += 1;
        } else {
            result.unwrap();
            last_output = s.advance(&flags, 0.2 * v[2], Task::At).unwrap();
        }
        assert_eq!(s.steps(), v[6] as usize, "{row}");
        assert_eq!(last_output.0, v[7]);
        for (value, &expected) in last_output.1.iter().zip(&v[8..12]) {
            let diff = (value - expected).abs();
            assert!(diff < 2e-10, "{row}: {value} vs {expected}");
            worst = worst.max(diff);
        }
    }
    assert_eq!(rejected, 48);
    eprintln!("largest fixed-method state difference {worst:e}");
}

#[test]
fn rejected_reconfiguration_preserves_the_accepted_history() {
    let problem = Diagonal(2);
    let options = Options::default();
    let mut solver = dlsode(
        &problem,
        0.,
        [1.; 4],
        0.2,
        [1e-8; 4],
        [1e-10; 4],
        options,
        Method::Bdf,
        Iteration::Functional,
    )
    .unwrap();
    let limits = StepLimits {
        bdf_order: 2,
        ..Default::default()
    };
    solver.set_step_limits(limits).unwrap();
    let (lr, li) = solver.dlsode_work_lengths().unwrap();
    solver.set_dlsode_work_lengths(lr, li).unwrap();
    assert_eq!(
        solver.set_step_limits(StepLimits::default()),
        Err(SolverError::InvalidInput)
    );
    solver.advance(&problem, 0.2, Task::At).unwrap();
    let mut control = solver.clone();
    assert_eq!(
        solver.reconfigure_dlsode(Method::Bdf, Iteration::Chord, options, limits),
        Err(SolverError::InvalidInput)
    );
    assert_eq!(solver.dlsode_work_lengths(), Some((lr, li)));
    assert_eq!(
        solver.advance(&problem, 0.4, Task::At).unwrap(),
        control.advance(&problem, 0.4, Task::At).unwrap()
    );
}
