use grtrans_transfer::odepack::{
    hessenberg::{dhefa, dhels, dheqr, dhesl},
    linpack::MatrixError,
};

const MAX: usize = 6;
const LD: usize = MAX + 3;
fn input(kind: usize, scenario: usize) -> Vec<f64> {
    let mut a = vec![-77.; LD * MAX];
    for j in 1..=MAX {
        let col = &mut a[(j - 1) * LD..j * LD];
        for i in 1..=MAX + kind - 1 {
            col[i - 1] = if i <= j + 1 {
                (((13 * i + 19 * j + i * j) % 31) as f64 - 15.) / 8.
            } else {
                0.
            };
        }
        let sign = if j % 2 == 0 { 1. } else { -1. };
        match scenario {
            1 => col[j - 1] += 8.,
            2 => col[j] = sign * 4.,
            3 => {
                col[j - 1] = sign * 3.;
                col[j] = 3.;
            }
            4 => {
                col[j] = 0.;
                if j % 2 == 1 {
                    col[j - 1] = 0.;
                }
            }
            5 if j == MAX => col[..=MAX].fill(0.),
            _ => {}
        }
    }
    a
}

#[test]
fn full_and_incremental_factors_and_solutions_match_odepack() {
    let mut fixture = include_str!("../../../reference/fixtures/fortran/hessenberg.txt").lines();
    let mut worst = 0f64;
    let mut fields = 0;
    let mut compare = |actual: &[f64], line: &str| {
        let reference: Vec<f64> = line
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        assert_eq!(reference.len(), actual.len());
        for (&x, r) in actual.iter().zip(reference) {
            let diff = (x - r).abs() / r.abs().max(1.);
            assert!(diff < 2e-13, "{x:e} vs {r:e}");
            worst = worst.max(diff);
            fields += 1;
        }
    };
    for kind in 1..=2 {
        for scenario in 1..=5 {
            let original = input(kind, scenario);
            for mode in 1..=2 {
                let mut a = original.clone();
                let mut pivots = [usize::MAX; MAX + 2];
                let mut rotations = [(-921., -921.); MAX + 2];
                for n in 1..=MAX {
                    let append = mode == 2 && n > 1;
                    if !append {
                        a.copy_from_slice(&original);
                        pivots.fill(usize::MAX);
                        rotations.fill((-921., -921.));
                    }
                    let mut b: Vec<f64> = (1..=MAX + 3)
                        .map(|i| {
                            let sign = if i % 2 == 0 { 1. } else { -1. };
                            sign * (7 * i + 3 * n) as f64 / 8.
                        })
                        .collect();
                    let original_b = b.clone();
                    let info = if kind == 1 {
                        dhefa(&mut a, LD, n, &mut pivots, append).unwrap()
                    } else {
                        dheqr(&mut a, LD, n, &mut rotations, append).unwrap()
                    };
                    let header: Vec<usize> = fixture
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|s| s.parse().unwrap())
                        .collect();
                    assert_eq!(header, [kind, scenario, mode, n, info]);
                    let rows = n + kind - 1;
                    for j in 0..n {
                        let col = j * LD;
                        compare(&a[col..col + rows], fixture.next().unwrap());
                        assert_eq!(a[col + rows..col + LD], original[col + rows..col + LD]);
                    }
                    assert_eq!(a[n * LD..], original[n * LD..]);
                    if kind == 1 {
                        let ip: Vec<usize> = fixture
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|s| s.parse().unwrap())
                            .collect();
                        assert_eq!(ip, pivots[..n]);
                        assert!(pivots[n..].iter().all(|&p| p == usize::MAX));
                    } else {
                        let q: Vec<_> = rotations[..n].iter().flat_map(|&(c, s)| [c, s]).collect();
                        compare(&q, fixture.next().unwrap());
                        assert!(rotations[n..].iter().all(|&v| v == (-921., -921.)));
                    }
                    let singular = (0..n).find(|&i| a[i * LD + i] == 0.);
                    let result = if kind == 1 {
                        dhesl(&a, LD, n, &pivots, &mut b)
                    } else {
                        dhels(&a, LD, n, &rotations, &mut b)
                    };
                    if let Some(i) = singular {
                        assert_eq!(result, Err(MatrixError::Singular(i + 1)));
                        assert_eq!(b, original_b);
                    } else {
                        result.unwrap();
                    }
                    compare(&b[..rows], fixture.next().unwrap());
                    assert_eq!(b[rows..], original_b[rows..]);
                }
            }
        }
    }
    assert!(fixture.next().is_none());
    println!("Compared {fields} numeric entries, maximum scaled difference {worst:e}");
}

#[test]
fn invalid_inputs_leave_rhs_and_factor_buffers_intact() {
    let a = input(1, 1);
    let mut bad = a.clone();
    let mut piv = [99; 5];
    assert_eq!(
        dhefa(&mut bad, LD, 4, &mut piv, true),
        Err(MatrixError::InvalidPivots)
    );
    assert_eq!(bad, a);
    let mut rhs = [3.; 5];
    assert_eq!(
        dhesl(&a, LD, 4, &piv, &mut rhs),
        Err(MatrixError::InvalidPivots)
    );
    assert_eq!(rhs, [3.; 5]);
    assert_eq!(
        dheqr(&mut bad, LD, 4, &mut [(0., 0.); 3], false),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(bad, a);
    assert_eq!(
        dhels(&a, LD, 4, &[(0., 0.); 4], &mut rhs[..4]),
        Err(MatrixError::InsufficientStorage)
    );
    assert_eq!(rhs, [3.; 5]);
}

#[test]
fn orthogonalization_window_and_second_projection_match_odepack() {
    use grtrans_transfer::odepack::hessenberg::dorthog;
    let mut rows =
        include_str!("../../../reference/fixtures/fortran/krylov_orthogonalize.txt").lines();
    let mut corrected = 0;
    for scenario in 1..=8 {
        let header = rows.next().unwrap().strip_prefix("basis ").unwrap();
        let numbers: Vec<f64> = header
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        let (basis, remainder) = numbers.as_chunks::<4>();
        assert!(remainder.is_empty());
        assert_eq!(basis.len(), 3);
        for window in 0..5 {
            let row: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(row.len(), 17);
            assert_eq!(row[..2], [scenario as f64, window as f64]);
            corrected += row[2] as usize;
            let mut vector: [f64; 4] = row[3..7].try_into().unwrap();
            let mut column = [-91.; 5];
            let length = dorthog(&mut vector, basis, &mut column, window).unwrap();
            let actual = vector.into_iter().chain([length]).chain(column);
            for (a, &r) in actual.zip(&row[7..]) {
                assert!(
                    (a - r).abs() <= r.abs() * 3e-13 + f64::from_bits(8),
                    "{scenario}, {window}: {a:e} vs {r:e}"
                );
            }
        }
    }
    assert!(rows.next().is_none());
    assert_eq!(corrected, 2);
}
