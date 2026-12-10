use grtrans_transfer::odepack::blas::{daxpy, dcopy, ddot, dnrm2, dscal, idamax, VectorError};

#[test]
fn strided_vector_operations_match_the_bundled_fortran() {
    let x: [f64; 24] = std::array::from_fn(|i| ((7 * (i + 1)) % 11) as f64 - 5.);
    let y: [f64; 24] = std::array::from_fn(|i| (((5 * (i + 1)) % 13) as f64 - 6.) / 4.);
    let mut lines = include_str!("../../../reference/fixtures/fortran/odepack_blas.txt").lines();
    let mut counts = [0; 2];
    let mut worst = 0f64;
    while let Some(line) = lines.next() {
        let mut f = line.split_whitespace();
        let kind = f.next().unwrap();
        let n = f.next().unwrap().parse().unwrap();
        let ix = f.next().unwrap().parse().unwrap();
        match kind {
            "vector" => {
                let iy = f.next().unwrap().parse().unwrap();
                let imax = f.next().unwrap().parse::<usize>().unwrap();
                let dot = f.next().unwrap().parse::<f64>().unwrap();
                assert!(f.next().is_none());
                assert_eq!(idamax(n, &x, ix).unwrap(), imax);
                assert_eq!(ddot(n, &x, ix, &y, iy).unwrap(), dot);
                let (mut ax, mut copy, mut scaled) = (y, y, x);
                daxpy(n, -0.375, &x, ix, &mut ax, iy).unwrap();
                dcopy(n, &x, ix, &mut copy, iy).unwrap();
                dscal(n, -0.375, &mut scaled, ix).unwrap();
                let mut want = lines.next().unwrap().split_whitespace();
                for got in ax.into_iter().chain(copy).chain(scaled) {
                    assert_eq!(
                        got,
                        want.next().unwrap().parse::<f64>().unwrap(),
                        "n={n}, increments {ix}, {iy}"
                    );
                }
                assert!(want.next().is_none());
                counts[0] += 1;
            }
            "norm" => {
                let want = f.next().unwrap().parse::<f64>().unwrap();
                let x: Vec<f64> = f.map(|v| v.parse().unwrap()).collect();
                let got = dnrm2(n, &x, ix).unwrap();
                if want.is_nan() {
                    assert!(got.is_nan());
                } else if want == 0. {
                    assert_eq!(got, 0.);
                } else {
                    let error = (got - want).abs() / want;
                    assert!(error < 1e-15, "stride {ix}: {got} vs {want}");
                    worst = worst.max(error);
                }
                counts[1] += 1;
            }
            _ => panic!("unexpected fixture row"),
        }
    }
    assert_eq!(counts, [56, 27]);
    eprintln!("strided BLAS cases {counts:?}, maximum relative norm error {worst:e}");
}

#[test]
fn invalid_storage_and_empty_operations_do_not_touch_data() {
    let x = [2., -3.];
    let mut y = [8., 9.];
    assert_eq!(
        dcopy(2, &x, 1, &mut y, 2),
        Err(VectorError::InsufficientStorage)
    );
    assert_eq!(
        daxpy(2, 1., &x, -2, &mut y, 1),
        Err(VectorError::InsufficientStorage)
    );
    assert_eq!(
        dscal(usize::MAX, 0., &mut y, isize::MIN),
        Err(VectorError::InsufficientStorage)
    );
    assert_eq!(ddot(2, &x, 2, &y, 1), Err(VectorError::InsufficientStorage));
    assert_eq!(
        idamax(2, &x, isize::MIN),
        Err(VectorError::InsufficientStorage)
    );
    assert_eq!(dnrm2(2, &x, 0), Err(VectorError::NonPositiveNormIncrement));
    assert_eq!(dnrm2(2, &x, -1), Err(VectorError::NonPositiveNormIncrement));
    daxpy(5, 0., &[], 1, &mut y, 1).unwrap();
    assert_eq!(y, [8., 9.]);
    assert_eq!(dnrm2(0, &[], 0), Ok(0.));
    assert_eq!(idamax(0, &[], 1), Ok(0));
    assert_eq!(idamax(3, &[-4., 4., 2.], -1), Ok(2));
}
