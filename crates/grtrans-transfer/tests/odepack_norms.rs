use grtrans_transfer::odepack::norms::{dbnorm, dewset, dfnorm, dmnorm, dvnorm};

fn numbers<'a>(fields: impl Iterator<Item = &'a str>) -> Vec<f64> {
    fields.map(|s| s.parse().unwrap()).collect()
}

#[test]
fn solver_weights_and_norms_match_native_layouts() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/odepack_norms.txt").lines();
    let mut state = Vec::new();
    let mut rel = Vec::new();
    let mut abs = Vec::new();
    let mut dense = Vec::new();
    let mut weights = Vec::new();
    let mut worst = 0_f64;
    let mut count = 0;
    let mut overflows = 0;
    let mut compare = |got: f64, expected: f64| {
        count += 1;
        if expected.is_infinite() {
            assert_eq!(got, expected);
            overflows += 1;
        } else if expected == 0. {
            assert_eq!(got, expected);
        } else {
            assert!(got.is_finite());
            worst = worst.max((got - expected).abs() / expected.abs());
        }
    };
    while let Some(line) = lines.next() {
        let mut fields = line.split_whitespace();
        match fields.next().unwrap() {
            "size" => {
                let n: usize = fields.next().unwrap().parse().unwrap();
                state = numbers(lines.next().unwrap().split_whitespace());
                rel = numbers(lines.next().unwrap().split_whitespace());
                abs = numbers(lines.next().unwrap().split_whitespace());
                dense = numbers(lines.next().unwrap().split_whitespace());
                assert_eq!(
                    (state.len(), rel.len(), abs.len(), dense.len()),
                    (n, n, n, n * n)
                );
            }
            "weight" => {
                let mode: usize = fields.next().unwrap().parse().unwrap();
                let r = if mode <= 2 { &rel[..1] } else { &rel };
                let a = if mode == 1 || mode == 3 {
                    &abs[..1]
                } else {
                    &abs
                };
                let mut out = vec![0.; state.len()];
                dewset(&state, r, a, &mut out);
                let reference = numbers(fields);
                assert_eq!(out.len(), reference.len());
                for (got, want) in out.into_iter().zip(reference) {
                    compare(got, want)
                }
            }
            "norm" => {
                let values = numbers(fields);
                let n = state.len();
                assert_eq!(values.len(), n + 3);
                weights = values[..n].to_vec();
                compare(dvnorm(&state, &weights), values[n]);
                compare(dmnorm(&state, &weights), values[n + 1]);
                compare(dfnorm(&dense, &weights).unwrap(), values[n + 2]);
            }
            "band" => {
                let lower: usize = fields.next().unwrap().parse().unwrap();
                let upper: usize = fields.next().unwrap().parse().unwrap();
                let leading: usize = fields.next().unwrap().parse().unwrap();
                let n = state.len();
                let mut packed = vec![1e300; leading * n];
                for col in 0..n {
                    for row in col.saturating_sub(upper)..=(col + lower).min(n - 1) {
                        packed[col * leading + row + upper - col] = dense[col * n + row];
                    }
                }
                compare(
                    dbnorm(&packed, leading, lower, upper, &weights).unwrap(),
                    fields.next().unwrap().parse().unwrap(),
                );
            }
            name => panic!("unexpected {name}"),
        }
    }
    eprintln!("{count} comparisons, {overflows} overflows, max relative difference {worst:e}");
    assert_eq!(count, 1135);
    assert_eq!(overflows, 4);
    assert!(worst < 2e-14);
}

#[test]
fn short_storage_and_padding_are_distinguished() {
    use grtrans_transfer::odepack::linpack::MatrixError;
    assert_eq!(
        dfnorm(&[0.; 3], &[1.; 2]),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(
        dbnorm(&[0.; 8], 2, 1, 1, &[1.; 2]),
        Err(MatrixError::InvalidDimensions)
    );
    assert_eq!(
        dbnorm(&[0.; 6], 4, 1, 1, &[1.; 2]),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(dbnorm(&[0.; 7], 4, 1, 1, &[1.; 2]), Ok(0.));
}
