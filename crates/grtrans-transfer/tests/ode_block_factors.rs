use grtrans_transfer::odepack::{
    block::{ddecbt, dslsbt, dsolbt},
    linpack::MatrixError,
};
use std::{
    fmt::Debug,
    str::{FromStr, Lines},
};

fn row<T: FromStr>(lines: &mut Lines<'_>, label: &str) -> Vec<T>
where
    T::Err: Debug,
{
    let mut fields = lines.next().unwrap().split_whitespace();
    assert_eq!(fields.next(), Some(label));
    fields.map(|s| s.parse().unwrap()).collect()
}

fn compare(result: &[f64], expected: &[f64], case: &str) {
    assert_eq!(result.len(), expected.len());
    for (&value, &reference) in result.iter().zip(expected) {
        assert!(
            (value - reference).abs() <= 2e-14 * reference.abs().max(1.),
            "{case}: {value} versus {reference}"
        );
    }
}

#[test]
fn in_place_factors_partial_failures_and_both_solve_interfaces() {
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_block_factors.txt");
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let label = lines.next().unwrap();
        let dims: Vec<usize> = label
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let [_, m, n] = dims[..] else {
            panic!("invalid case")
        };
        let (mut a, mut b, mut c) = (
            row(&mut lines, "a"),
            row(&mut lines, "b"),
            row(&mut lines, "c"),
        );
        let mut ip = vec![999; m * n];
        let status = row::<i32>(&mut lines, "status")[0];
        let result = ddecbt(m, n, &mut a, &mut b, &mut c, &mut ip);
        let expected = match status {
            -1 => Err(MatrixError::InvalidDimensions),
            k => Ok(k as usize),
        };
        assert_eq!(result, expected, "{label}");
        assert_eq!(ip, row::<usize>(&mut lines, "pivots"), "{label}");
        let (da, db, dc) = (
            row::<f64>(&mut lines, "da"),
            row::<f64>(&mut lines, "db"),
            row::<f64>(&mut lines, "dc"),
        );
        compare(&a, &da, label);
        compare(&b, &db, label);
        compare(&c, &dc, label);
        if status != 0 {
            assert!(lines.next().is_none());
            continue;
        }
        // Import the Fortran-generated factors through the packed workspace entry point.
        let mut wm = vec![-987., 654.];
        for block in [&da, &db, &dc] {
            wm.extend(block);
        }
        let mut iwm = vec![-99; 20];
        iwm[..2].copy_from_slice(&[m as i32, n as i32]);
        iwm.extend(ip.iter().map(|&p| p as i32));
        for _ in 0..2 {
            let rhs = row::<f64>(&mut lines, "rhs");
            let expected = row::<f64>(&mut lines, "solution");
            let mut x = rhs.clone();
            dsolbt(m, n, &a, &b, &c, &ip, &mut x).unwrap();
            compare(&x, &expected, label);
            let mut x = rhs;
            dslsbt(&wm, &iwm, &mut x).unwrap();
            compare(&x, &expected, label);
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn bad_workspaces_preserve_the_rhs_and_oversized_buffers_preserve_the_tail() {
    let mut a = [1., 2., 3., 4., 999.];
    let mut b = [0.; 5];
    let mut c = [0.; 5];
    let mut ip = [99; 5];
    assert_eq!(ddecbt(1, 4, &mut a, &mut b, &mut c, &mut ip), Ok(0));
    assert_eq!((a[4], ip[4]), (999., 99));
    let initial = [2., 2., 3., 8., 765.];
    let mut x = initial;
    assert_eq!(
        dsolbt(1, 4, &a, &b, &c, &[1, 1, 1, 0], &mut x),
        Err(MatrixError::InvalidPivots)
    );
    assert_eq!(
        dslsbt(&[], &[1, 4], &mut x),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(
        dslsbt(&[], &[-1, 4], &mut x),
        Err(MatrixError::InvalidDimensions)
    );
    assert_eq!(x, initial);
    dsolbt(1, 4, &a, &b, &c, &ip, &mut x).unwrap();
    assert_eq!(x, [2., 1., 1., 2., 765.]);
}
