use grtrans_transfer::odepack::{nroc, OrderingError, SolverError, SparsePattern};

#[test]
fn matches_independent_yale_permutations_refactorization_and_both_solves() {
    let fixture = include_str!("../../../reference/fixtures/fortran/sparse_permutations.txt");
    let mut lines = fixture.lines();
    let mut row = |name: &str| {
        let line = lines.next().unwrap();
        let (key, values) = line.split_once(' ').unwrap();
        assert_eq!(key, name);
        values
            .split_whitespace()
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let indices = |v: &[f64]| v.iter().map(|&i| i as usize - 1).collect::<Vec<_>>();
    let mut worst = 0_f64;
    for seed in 0..7 {
        let case = row("case");
        assert_eq!(case[0], seed as f64);
        // The original driver treats the column-compressed Rust matrix as its transpose.
        let columns = indices(&case[1..8]);
        let rows = indices(&case[8..]);
        let ia = indices(&row("ia"));
        let ja = indices(&row("ja"));
        let a = row("a");
        let mut rhs = row("rhs");
        let mut matrix: Vec<Vec<_>> = ia
            .windows(2)
            .map(|r| (r[0]..r[1]).map(|j| (ja[j], a[j])).collect())
            .collect();
        let pattern = SparsePattern::new(
            matrix
                .iter()
                .map(|c| c.iter().map(|&(j, _)| j).collect())
                .collect(),
        )
        .unwrap();
        let mut inverse = vec![0; rows.len()];
        for (i, &j) in rows.iter().enumerate() {
            inverse[j] = i;
        }
        nroc(&mut matrix, &inverse).unwrap();
        assert_eq!(
            matrix.iter().flatten().map(|&(j, _)| j).collect::<Vec<_>>(),
            indices(&row("ja_sorted"))
        );
        assert_eq!(
            matrix.iter().flatten().map(|&(_, v)| v).collect::<Vec<_>>(),
            row("a_sorted")
        );
        let analysis = pattern.analyze_permuted(&rows, &columns).unwrap();
        assert_eq!(analysis.row_permutation(), rows);
        assert_eq!(analysis.permutation(), columns);
        let (lower, upper) = analysis.factor_nonzeros();
        assert_eq!([lower as f64, upper as f64].as_slice(), row("fill"));
        let mut lu = analysis.factor(&a).unwrap();
        for path in [1, 3, 2, 3, 4] {
            rhs.iter_mut().for_each(|v| *v += 0.125);
            if path == 2 {
                lu = analysis
                    .factor(&a.iter().map(|v| v * 1.25).collect::<Vec<_>>())
                    .unwrap();
            }
            let mut x = rhs.clone();
            if path == 4 {
                lu.solve(&mut x).unwrap();
            } else {
                lu.solve_transposed(&mut x).unwrap();
            }
            for (v, want) in x.into_iter().zip(row("solve")) {
                assert!(v.is_finite());
                worst = worst.max((v - want).abs());
            }
        }
    }
    let duplicate = row("duplicate");
    let mut rows = [vec![(0, 7.), (1, 6.)], vec![(1, 5.), (1, 4.)]];
    assert_eq!(
        nroc(&mut rows, &[1, 0]),
        Err(OrderingError::NativeFlag(duplicate[0] as usize))
    );
    assert_eq!(
        rows.iter().flatten().map(|&(i, _)| i).collect::<Vec<_>>(),
        indices(&duplicate[1..])
    );
    assert_eq!(
        rows.iter().flatten().map(|&(_, v)| v).collect::<Vec<_>>(),
        row("duplicate_values")
    );
    assert!(lines.next().is_none());
    eprintln!("245 native solution components, max absolute error {worst:e}");
    assert!(worst < 3e-14);
}

#[test]
fn rejects_invalid_row_and_column_permutations() {
    let p = SparsePattern::new(vec![vec![0], vec![1]]).unwrap();
    for perm in [&[1][..], &[2, 1], &[0, 0]] {
        assert_eq!(
            p.analyze_permuted(perm, &[0, 1]).unwrap_err(),
            SolverError::InvalidInput
        );
        assert_eq!(
            p.analyze_permuted(&[0, 1], perm).unwrap_err(),
            SolverError::InvalidInput
        );
    }
}
