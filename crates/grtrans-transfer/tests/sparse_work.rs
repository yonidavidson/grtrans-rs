use grtrans_transfer::odepack::{
    dlsodes, dlsodis, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem, Method, Options,
    ResidualError, ResidualPurpose, SparseCorrector, SparsePattern, SparseSource, System, Task,
};
#[path = "support/sparse_workspace.rs"]
mod sparse_workspace;

struct Decay;
impl<const N: usize> System<N> for Decay {
    fn rhs(&self, _: f64, y: &[f64; N]) -> [f64; N] {
        y.map(|v| -v)
    }
    fn sparse_jacobian_column(&self, _: f64, _: &[f64; N], col: usize) -> Option<[f64; N]> {
        let mut values = [0.; N];
        values[col] = -1.;
        Some(values)
    }
}
impl<const N: usize> ImplicitSystem<N> for Decay {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        _: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        Ok(std::array::from_fn(|i| -y[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], m: &mut ImplicitMatrix<N>) {
        for i in 0..N {
            m.add(i, i, 1.);
        }
    }
}
fn check<const N: usize>(expected: &[f64]) {
    let driver = expected[0] as usize;
    let mf = expected[1] as usize;
    let columns = || (0..N).map(|i| vec![i]).collect();
    let method = if mf % 100 < 20 {
        Method::Adams
    } else {
        Method::Bdf
    };
    let work = if driver == 1 {
        let source = match mf / 100 {
            0 => SparseSource::Supplied(SparsePattern::new(columns()).unwrap()),
            1 => SparseSource::Jacobian { threshold: 0. },
            _ => SparseSource::Differences { threshold: 0. },
        };
        let corrector = [
            SparseCorrector::Functional,
            SparseCorrector::Analytic,
            SparseCorrector::Numerical,
            SparseCorrector::Diagonal,
        ][mf % 10];
        let mut solver = dlsodes(
            &Decay,
            0.,
            [1.; N],
            0.1,
            [1e-6; N],
            [1e-8; N],
            Options::default(),
            method,
            corrector,
            source,
        )
        .unwrap();
        solver.advance(&Decay, 0.1, Task::At).unwrap();
        solver.dlsodes_workspace().unwrap()
    } else {
        let jac = |_: f64, _: &[f64; N], _: &[f64; N], m: &mut ImplicitMatrix<N>| {
            for i in 0..N {
                m.add(i, i, -1.);
            }
        };
        let source = if mf < 100 {
            ImplicitSparseSource::Supplied {
                mass: columns(),
                jacobian: columns(),
            }
        } else {
            ImplicitSparseSource::Driver {
                mass: (mf >= 300).then(columns),
            }
        };
        let mut solver = dlsodis(
            source,
            &Decay,
            (mf % 10 == 1).then_some(&jac),
            0.,
            [1.; N],
            Some([-1.; N]),
            0.1,
            [1e-6; N],
            [1e-8; N],
            Options::default(),
            method,
        )
        .unwrap();
        solver.advance(0.1, Task::At).unwrap();
        solver.dlsodis_workspace().unwrap()
    };
    sparse_workspace::compare(work, expected);
}

#[test]
fn diagonal_and_scalar_sparse_workspaces_match_fortran() {
    let rows = include_str!("../../../reference/fixtures/fortran/sparse_diagonal_work.txt");
    assert_eq!(rows.lines().count(), 20);
    for line in rows.lines() {
        let row: Vec<_> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        match row[3] as usize {
            1 => check::<1>(&row),
            4 => check::<4>(&row),
            _ => panic!("unexpected native dimension"),
        }
    }
}
