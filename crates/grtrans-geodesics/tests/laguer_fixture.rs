use grtrans_geodesics::geokerr::special::{laguer, laguer_with_iterations};
use num_complex::Complex64;

#[test]
fn laguerre_roots_and_iteration_counts() {
    let data = include_str!("../../../reference/fixtures/fortran/geokerr_laguer.txt");
    assert_eq!(data.lines().skip(1).count(), 10);
    for (i, line) in data.lines().skip(1).enumerate() {
        let mut fields = line.split_whitespace();
        let degree = fields.next().unwrap().parse().unwrap();
        let iterations = fields.next().unwrap().parse().unwrap();
        let mut complex = || {
            Complex64::new(
                fields.next().unwrap().parse().unwrap(),
                fields.next().unwrap().parse().unwrap(),
            )
        };
        let start = complex();
        let expected = complex();
        let a: Vec<_> = (0..=degree).map(|_| complex()).collect();
        assert!(fields.next().is_none());
        let (root, count) = laguer_with_iterations(&a, degree, start);
        assert_eq!(count, iterations, "case {}", i + 1);
        let error = (root - expected).norm();
        eprintln!("case {} difference {error:e}", i + 1);
        // Near a double root the residual reaches the native stopping threshold while
        // the root itself can still differ by order sqrt(machine epsilon).
        let tolerance = if degree == 2 { 4e-8 } else { 2e-14 };
        assert!(error < tolerance, "case {}: {root} vs {expected}", i + 1);
        assert_eq!(laguer(&a, degree, start, 0), root);
    }
}
