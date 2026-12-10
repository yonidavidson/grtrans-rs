use grtrans_core::bessel::{besselk, besselk0, besselk1, poly, poly_msk};

#[test]
fn k_decay_through_the_last_representable_values() {
    let reference = include_str!("../../../reference/fixtures/fortran/bessel_tails.txt");
    let mut worst = 0;
    assert_eq!(reference.lines().count(), 20);
    for line in reference.lines() {
        let values: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let x = values[0];
        let actual = [
            besselk0(x),
            besselk1(x),
            besselk(0, x),
            besselk(2, x),
            besselk(5, x),
        ];
        for (actual, &expected) in actual.into_iter().zip(&values[1..]) {
            assert_eq!(actual == 0., expected == 0., "zero cutoff at {x}");
            let ulps = actual.to_bits().abs_diff(expected.to_bits());
            assert!(
                ulps <= 8,
                "K at {x}: {actual:e} vs {expected:e} ({ulps} ULP)"
            );
            worst = worst.max(ulps);
        }
    }
    eprintln!("maximum K difference {worst} ULP");
}

#[test]
fn masked_and_unmasked_polynomials() {
    let coefficients = [1.125, -7., 2.5, 0.25];
    let reference = include_str!("../../../reference/fixtures/fortran/bessel_polynomials.txt");
    let rows: Vec<Vec<f64>> = reference
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), 90);
    for group in rows.as_chunks::<6>().0 {
        let coeffs = &coefficients[..group[0][0] as usize];
        let x: Vec<_> = group.iter().map(|v| v[2]).collect();
        let mask: Vec<_> = group.iter().map(|v| v[3] != 0.).collect();
        let result = poly_msk(&x, coeffs, &mask);
        for (i, row) in group.iter().enumerate() {
            assert_eq!(poly(x[i], coeffs), row[4]);
            assert_eq!(result[i], row[5]);
        }
    }
    assert!(poly_msk(&[], &coefficients, &[]).is_empty());
    assert_eq!(
        poly_msk(&[f64::NAN, 2.], &coefficients, &[false, true]),
        [0., poly(2., &coefficients)]
    );
}
