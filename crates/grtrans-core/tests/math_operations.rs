use grtrans_core::math::{cum_sum, dot_product_arr, tsum, zbrent, zbrent_array};

#[test]
fn matches_native_reductions_and_scalar_and_vector_brent_iterations() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/math_operations.txt")
        .lines()
        .peekable();
    let mut row = |name: &str| {
        let (key, text) = lines.next().unwrap().split_once(' ').unwrap();
        assert_eq!(name, key);
        text.split_whitespace()
            .map(|n| n.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let mut worst = 0_f64;
    let mut nvalues = 0;
    let mut compare = |a: &[f64], b: &[f64]| {
        assert_eq!(a.len(), b.len());
        for (&actual, &reference) in a.iter().zip(b) {
            let diff = (actual - reference).abs();
            assert!(diff <= 4e-13, "{actual} vs {reference}");
            worst = worst.max(diff);
            nvalues += 1;
        }
    };
    let a = row("a");
    let b = row("b");
    compare(&dot_product_arr(&a, &b, 3, 4), &row("dot"));
    let x = row("x");
    let y = row("y");
    compare(&tsum(&x, &y), &row("integral"));
    compare(&cum_sum(&y), &row("cumulative"));
    let lo = row("lo");
    let hi = row("hi");
    let mut targets = row("target");
    for (i, &target) in targets.iter().enumerate() {
        let root = zbrent(
            |v| {
                compare(&[v], &row("step"));
                v * v * v - target
            },
            lo[i],
            hi[i],
            1e-11,
        );
        compare(&[root], &row("root"));
    }
    for suite in 0..2 {
        if suite == 1 {
            targets = row("target2");
        }
        let roots = zbrent_array(
            |v| {
                compare(v, &row("batch"));
                v.iter()
                    .zip(&targets)
                    .map(|(&v, target)| v * v * v - target)
                    .collect()
            },
            &lo,
            &hi,
            1e-11,
        );
        compare(&roots, &row("roots"));
    }
    assert!(lines.next().is_none());
    eprintln!("{nvalues} native values; maximum absolute error {worst:e}");
}
