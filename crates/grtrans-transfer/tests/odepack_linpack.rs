use grtrans_transfer::odepack::linpack::{dgbfa, dgbsl, dgefa, dgesl, MatrixError};

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}
#[test]
fn native_dense_and_band_factors_and_transposed_solves() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/odepack_linpack.txt").lines();
    let mut cases = 0;
    let mut singular = 0;
    let mut max_error = [0_f64; 3];
    let mut counts = [0usize; 3];
    let mut exact = [0usize; 3];
    let mut compare = |values: &[f64], reference: &[f64], group: usize, case: &str| {
        assert_eq!(values.len(), reference.len());
        for (&v, &r) in values.iter().zip(reference) {
            let error = (v - r).abs() / r.abs().max(1.);
            assert!(error < 5e-13, "{case}, group {group}: {v} vs {r}");
            max_error[group] = max_error[group].max(error);
            exact[group] += usize::from(v == r);
            counts[group] += 1;
        }
    };
    while let Some(line) = lines.next() {
        let fields: Vec<usize> = line
            .strip_prefix("matrix ")
            .unwrap()
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        let [band, n, lda, ml, mu, _]: [usize; 6] = fields.try_into().unwrap();
        let mut a = numbers(lines.next().unwrap());
        let status = if band == 1 {
            dgbfa(&mut a, lda, n, ml, mu)
        } else {
            dgefa(&mut a, lda, n)
        }
        .unwrap();
        let info: Vec<usize> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        assert_eq!(status.info, info[0], "{line}");
        assert_eq!(status.pivots, &info[1..], "{line}");
        compare(&a, &numbers(lines.next().unwrap()), 0, line);
        cases += 1;
        if status.info != 0 {
            singular += 1;
            continue;
        }
        for transpose in [false, true] {
            let mut b: Vec<_> = (1..=n + 2)
                .map(|i| (i as f64 - 3.) * 0.125 + 0.0625)
                .collect();
            if band == 1 {
                dgbsl(&a, lda, n, ml, mu, &status.pivots, &mut b, transpose)
            } else {
                dgesl(&a, lda, n, &status.pivots, &mut b, transpose)
            }
            .unwrap();
            compare(
                &b,
                &numbers(lines.next().unwrap()),
                1 + usize::from(transpose),
                line,
            );
        }
    }
    eprintln!("LINPACK {cases} matrices, {singular} singular; factor, solve and transpose results {exact:?}/{counts:?}, max scaled errors {max_error:?}");
    assert_eq!(cases, 168);
    assert!(singular >= 56);
}

#[test]
fn malformed_inputs_are_rejected_before_mutation() {
    let mut a = [1., 2., 3., 4., 5., 6.];
    let original = a;
    assert_eq!(dgefa(&mut a, 1, 2), Err(MatrixError::InvalidDimensions));
    assert_eq!(
        dgefa(&mut a, usize::MAX, 2),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(
        dgbfa(&mut a, 3, 2, 1, 1),
        Err(MatrixError::InvalidDimensions)
    );
    assert_eq!(
        dgbfa(&mut a, 4, 2, 1, 1),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(a, original);
    let mut b = [3., 4.];
    assert_eq!(
        dgesl(&a, 3, 2, &[3, 2], &mut b, true),
        Err(MatrixError::InvalidPivots)
    );
    assert_eq!(
        dgbsl(&[0., 1.], 1, 2, 0, 0, &[1, 2], &mut b, false),
        Err(MatrixError::Singular(1))
    );
    assert_eq!(b, [3., 4.]);
    assert_eq!(dgefa(&mut [], 0, 0), Err(MatrixError::InvalidDimensions));
}
