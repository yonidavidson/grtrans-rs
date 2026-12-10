use grtrans_transfer::odepack::{
    dlsodis, ImplicitMatrix, ImplicitSparseSource, ImplicitSystem, InitialDerivativeFailure,
    Method, Options, ResidualError, ResidualJacobian, ResidualPurpose, SolverError,
    SparseAllocation,
};
use std::cell::Cell;

struct Problem {
    mode: usize,
    calls: Cell<usize>,
    columns: Cell<usize>,
}
impl<const N: usize> ImplicitSystem<N> for Problem {
    fn residual(
        &self,
        _: f64,
        y: &[f64; N],
        s: &[f64; N],
        purpose: ResidualPurpose,
    ) -> Result<[f64; N], ResidualError> {
        self.calls.set(self.calls.get() + 1);
        if *s == [0.; N] && *y == std::array::from_fn(|i| (i + 1) as f64) {
            assert_eq!(purpose, ResidualPurpose::Full);
            match self.mode {
                2 => return Err(ResidualError::Stop),
                3 => return Err(ResidualError::Retry),
                _ => {}
            }
        }
        Ok(std::array::from_fn(|i| -y[i] - s[i]))
    }
    fn add_mass(&self, _: f64, _: &[f64; N], m: &mut ImplicitMatrix<N>) {
        // One Rust callback fills the columns requested separately by Fortran.
        self.columns.set(self.columns.get() + N);
        for j in 0..N {
            if self.mode != 1 || j + 1 != N {
                m.add(j, j, 1.);
            }
        }
    }
}
fn jac<const N: usize>(_: f64, _: &[f64; N], _: &[f64; N], m: &mut ImplicitMatrix<N>) {
    for j in 0..N {
        m.add(j, j, -1.);
    }
}

fn compare<const N: usize>(row: &[i32], packed: bool) {
    let mf = row[1] as usize;
    let moss = (mf / 100) as u8;
    let cap = row[2] as usize;
    let mode = row[3] as usize;
    let method = if mf / 10 % 10 == 1 {
        Method::Adams
    } else {
        Method::Bdf
    };
    let mut iw = vec![0; 30];
    for _ in 0..2 {
        iw.extend(1..=N as i32 + 1);
        iw.extend(1..=N as i32);
    }
    let source = if packed {
        SparseAllocation::dlsodis_work_arrays(iw, 1200, moss)
    } else {
        ImplicitSparseSource::<N>::from_iwork(&iw, moss)
            .unwrap()
            .into()
    };
    let problem = Problem {
        mode,
        calls: Cell::new(0),
        columns: Cell::new(0),
    };
    let jacobian = (mf % 10 == 1).then_some(&jac::<N> as &ResidualJacobian<'_, N>);
    let error = dlsodis(
        source.with_initial_order(cap),
        &problem,
        jacobian,
        0.,
        std::array::from_fn(|i| (i + 1) as f64),
        None,
        0.3,
        [1e-6; N],
        [1e-8; N],
        Options::default(),
        method,
    )
    .err()
    .unwrap();
    assert_eq!(row[4], -8);
    assert_eq!(problem.calls.get(), row[10] as usize);
    assert_eq!(problem.columns.get(), row[11] as usize);
    if !packed {
        assert_eq!(
            error,
            match mode {
                1 => SolverError::SingularMass,
                2 => SolverError::ResidualStop,
                _ => SolverError::ResidualRetry,
            }
        );
        return;
    }
    let SolverError::SparseInitialDerivative { reason, workspace } = error else {
        panic!("{row:?}: {error}")
    };
    assert_eq!(
        reason,
        match mode {
            1 => InitialDerivativeFailure::SingularMass,
            2 => InitialDerivativeFailure::Residual(ResidualError::Stop),
            _ => InitialDerivativeFailure::Residual(ResidualError::Retry),
        }
    );
    let structure = workspace.structure.as_ref().unwrap();
    let actual = [
        workspace.real_words,
        workspace.integer_words,
        workspace.history_offset,
        structure.column_pointers_offset,
        structure.row_indices_offset,
    ];
    assert_eq!(actual.map(|v| v as i32), row[5..10], "{row:?}");
    let packed_structure: Vec<i32> = structure
        .column_pointers
        .iter()
        .chain(&structure.row_indices)
        .map(|&v| v as i32)
        .collect();
    assert_eq!(packed_structure, row[12..], "{row:?}");
}

#[test]
fn failed_mass_solves_keep_the_native_sparse_outputs() {
    let mut count = 0;
    for line in include_str!("../../../reference/fixtures/fortran/dlsodis_initial_mass.txt").lines()
    {
        let row: Vec<i32> = line
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        for packed in [true, false] {
            match row[0] {
                1 => compare::<1>(&row, packed),
                4 => compare::<4>(&row, packed),
                9 => compare::<9>(&row, packed),
                _ => panic!("{line}"),
            }
        }
        count += 1;
    }
    assert_eq!(count, 360);
}
