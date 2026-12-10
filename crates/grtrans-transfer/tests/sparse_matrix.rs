use grtrans_transfer::odepack::{SolverError, SparsePattern};

#[test]
fn matches_native_order_groups_fill_and_solutions() {
    let mut rows = include_str!("../../../reference/fixtures/fortran/sparse_matrix.txt").lines();
    let ints = |row: &str| {
        row.split_whitespace()
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut worst = 0_f64;
    for seed in 1..=36 {
        let header = ints(rows.next().unwrap());
        let n = 1 + 13 * seed % 25;
        let mut columns = vec![Vec::new(); n];
        let mut values = Vec::new();
        for (col, rows) in columns.iter_mut().enumerate() {
            let j = col + 1;
            for i in 1..=n {
                if i != j && (i * 17 + j * 11 + seed * (i + j) + 3 * i * j) % 23 >= seed % 12 {
                    continue;
                }
                rows.push(i - 1);
                let v = ((i * 7 + 4 * seed + 300 - j * 3) % 19) as f64 - 9.;
                values.push(v / 32. + if i == j { 6. } else { 0. });
            }
        }
        let pattern = SparsePattern::new(columns).unwrap();
        let analysis = pattern.analyze();
        let (lower, upper) = analysis.factor_nonzeros();
        assert_eq!(
            header,
            [
                seed,
                n,
                pattern.nonzeros(),
                lower,
                upper,
                pattern.groups().len()
            ],
            "fill case {seed}"
        );
        let order: Vec<_> = analysis.permutation().iter().map(|i| i + 1).collect();
        assert_eq!(order, ints(rows.next().unwrap()), "permutation {seed}");
        let mut groups = vec![1];
        for group in pattern.groups() {
            groups.push(groups.last().unwrap() + group.len());
        }
        groups.extend(pattern.groups().iter().flatten().map(|i| i + 1));
        assert_eq!(groups, ints(rows.next().unwrap()), "groups {seed}");
        let lu = analysis.factor(&values).unwrap();
        for transposed in [false, true] {
            let mut x: Vec<_> = (1..=n).map(|j| (j as f64 - 3.) / 7.).collect();
            if transposed {
                lu.solve_transposed(&mut x).unwrap()
            } else {
                lu.solve(&mut x).unwrap()
            }
            let row = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse::<f64>().unwrap());
            for (v, native) in x.iter().zip(row) {
                assert!(v.is_finite());
                worst = worst.max((v - native).abs());
            }
        }
    }
    assert!(worst < 2e-14, "maximum absolute solve error {worst:e}");
    assert!(rows.next().is_none());
}

#[test]
fn fills_missing_diagonals_and_checks_invalid_matrices() {
    assert!(SparsePattern::new(vec![vec![1]]).is_err());
    assert!(SparsePattern::new(vec![vec![0, 0]]).is_err());
    let p = SparsePattern::new(vec![vec![1], vec![]]).unwrap();
    assert_eq!(p.columns(), [vec![1, 0], vec![1]]);
    let s = p.analyze();
    assert_eq!(
        s.factor(&[0., 0., 0.]).unwrap_err(),
        SolverError::SingularMatrix
    );
    assert_eq!(s.factor(&[1.]).unwrap_err(), SolverError::InvalidInput);
}
