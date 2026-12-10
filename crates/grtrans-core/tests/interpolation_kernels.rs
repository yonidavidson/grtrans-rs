use grtrans_core::interpolate::*;

#[test]
fn matches_slatec_coefficients_derivatives_and_real_interpolation_overloads() {
    let fixture = include_str!("../../../reference/fixtures/fortran/interpolation_kernels.txt");
    let mut lines = fixture.lines();
    let mut row = |name: &str| {
        let (label, numbers) = lines.next().unwrap().split_once(' ').unwrap();
        assert_eq!(label, name);
        numbers
            .split_whitespace()
            .map(|n| n.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut worst = 0_f64;
    let mut compared = 0;
    let mut check = |actual: f64, expected: f64| {
        let err = (actual - expected).abs() / expected.abs().max(1.);
        assert!(err <= 2e-6, "{actual} vs {expected}");
        worst = worst.max(err);
        compared += 1;
    };
    let mut x: Vec<_> = row("x").into_iter().map(|v| v as f32).collect();
    let y: Vec<_> = row("y").into_iter().map(|v| v as f32).collect();
    for n in 1..=7 {
        let mut coeff = [-100.; 7];
        polint(&x[..n], &y[..n], &mut coeff).unwrap();
        for (v, expected) in coeff.into_iter().zip(row("coefficients")) {
            check(v.into(), expected);
        }
        for _ in 0..3 {
            for d in 0..=9 {
                let values = row("eval");
                assert_eq!(values.len(), d + 2);
                let mut derivatives = vec![f32::NAN; d];
                let value = polyvl(&x[..n], &coeff, values[0] as f32, &mut derivatives).unwrap();
                check(value.into(), values[1]);
                for (v, &expected) in derivatives.iter().zip(&values[2..]) {
                    check((*v).into(), expected);
                }
            }
        }
    }
    let mut coeff = [-100.; 7];
    x[3] = x[1];
    assert_eq!(
        polint(&x, &y, &mut coeff),
        Err(PolynomialError::RepeatedAbscissa {
            first: 1,
            second: 3
        })
    );
    for (v, expected) in coeff.into_iter().zip(row("repeated")) {
        check(v.into(), expected);
    }

    for _ in 0..2 {
        let axis = row("axis");
        let queries = row("queries");
        let xf: Vec<_> = axis.iter().map(|&v| v as f32).collect();
        let qf: Vec<_> = queries.iter().map(|&v| v as f32).collect();
        for (i, (&q, &q32)) in queries.iter().zip(&qf).enumerate() {
            assert_eq!(locate_f32(&xf, q32), row("locate32")[0] as isize);
            assert_eq!(locate(&axis, q), row("locate64")[0] as isize);
            let start = 6 - i as isize;
            let b32 = hunt_f32(&xf, q32, start);
            let b64 = hunt(&axis, q, start);
            assert_eq!(b32, row("hunt32")[0] as isize);
            assert_eq!(b64, row("hunt64")[0] as isize);
            let (weight, index) = get_weight_f32(&xf, q32, b32);
            let expected = row("weight32");
            assert_eq!(index, expected[0] as isize);
            check(weight.into(), expected[1]);
            let (weight, index) = get_weight(&axis, q, b64);
            let expected = row("weight64");
            assert_eq!(index, expected[0] as isize);
            check(weight, expected[1]);
            check(get_weight_index_f32(&xf, q32).into(), row("index")[0]);
        }
        let (indices, weights) = get_weight_arr_f32(&xf, &qf);
        assert_eq!(
            indices,
            row("indices")
                .iter()
                .map(|&v| v as isize)
                .collect::<Vec<_>>()
        );
        for (v, expected) in weights.into_iter().zip(row("weights")) {
            check(v.into(), expected);
        }
    }
    for _ in 0..5 {
        let corners: [f64; 16] = row("corners").try_into().unwrap();
        let [t, x, y, z]: [f64; 4] = row("weights4").try_into().unwrap();
        let v = corners;
        let nums = [
            bilin(v[0], v[1], v[2], v[3], x, y),
            trilin((&v[..8]).try_into().unwrap(), x, y, z),
            quadlin(&v, t, x, y, z),
        ];
        for (v, expected) in nums.into_iter().zip(row("multi64")) {
            assert!((v - expected).abs() < 2e-14);
            check(v, expected);
        }
        let v = corners.map(|v| v as f32);
        let [t, x, y, z] = [t, x, y, z].map(|v| v as f32);
        let nums = [
            bilin_f32(v[0], v[1], v[2], v[3], x, y),
            trilin_f32((&v[..8]).try_into().unwrap(), x, y, z),
            quadlin_f32(&v, t, x, y, z),
        ];
        for (v, expected) in nums.into_iter().zip(row("multi32")) {
            check(v.into(), expected);
        }
    }
    assert!(lines.next().is_none());
    eprintln!("{compared} outputs, max error scaled by max(1, abs(reference)): {worst:e}");
}

#[test]
fn validates_polynomial_buffer_lengths() {
    let mut untouched = [77.];
    assert_eq!(polint(&[], &[], &mut untouched), Ok(()));
    assert_eq!(untouched, [77.]);
    assert_eq!(
        polint(&[1.], &[], &mut untouched),
        Err(PolynomialError::LengthMismatch)
    );
    assert_eq!(
        polyvl(&[], &[], 0., &mut []),
        Err(PolynomialError::EmptyPolynomial)
    );
    assert_eq!(
        polyvl(&[1.], &[], 0., &mut []),
        Err(PolynomialError::LengthMismatch)
    );
}
