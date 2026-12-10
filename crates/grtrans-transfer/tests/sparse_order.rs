use grtrans_transfer::odepack::{odrv, OrderingError};

fn integers(line: &str) -> Vec<usize> {
    line.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

#[test]
fn reproduces_all_ordering_paths_symmetric_storage_and_workspace_flags() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/sparse_order.txt").lines();
    let n = 6;
    for seed in 1..=3 {
        let original: Vec<Vec<_>> = (1..=n)
            .map(|i| {
                (i..=n)
                    .rev()
                    .filter(|j| (3 * i + j + seed) % 4 != 0 && !(i == n && seed == 3))
                    .map(|j| (j - 1, i as f64 * 2.5 - j as f64 / 8.))
                    .collect()
            })
            .collect();
        for path in 0..=6 {
            for words in 0..=75 {
                let mut rows = original.clone();
                let mut p = [2, 4, 1, 5, 0, 3];
                let mut ip = [0; 6];
                for (i, &j) in p.iter().enumerate() {
                    ip[j] = i;
                }
                let result = odrv(&mut rows, &mut p, &mut ip, words, path);
                let flag = match result {
                    Ok(()) => 0,
                    Err(OrderingError::NativeFlag(flag)) => flag,
                    Err(other) => panic!("{other:?}"),
                };
                let nz: usize = rows.iter().map(Vec::len).sum();
                assert_eq!(
                    integers(lines.next().unwrap()),
                    [seed, path as usize, words, flag, nz]
                );
                if flag != 0 {
                    assert_eq!(rows, original);
                }
                if flag == 0 && words == 75 {
                    assert_eq!(p.map(|x| x + 1).as_slice(), integers(lines.next().unwrap()));
                    assert_eq!(
                        ip.map(|x| x + 1).as_slice(),
                        integers(lines.next().unwrap())
                    );
                    let mut ia = vec![1];
                    for row in &rows {
                        ia.push(ia.last().unwrap() + row.len());
                    }
                    assert_eq!(ia, integers(lines.next().unwrap()));
                    let ja: Vec<_> = rows.iter().flatten().map(|(col, _)| col + 1).collect();
                    assert_eq!(ja, integers(lines.next().unwrap()));
                    let values: Vec<_> = rows.iter().flatten().map(|(_, v)| *v).collect();
                    assert_eq!(
                        values,
                        lines
                            .next()
                            .unwrap()
                            .split_whitespace()
                            .map(|v| v.parse::<f64>().unwrap())
                            .collect::<Vec<_>>()
                    );
                }
            }
        }
    }
    assert!(lines.next().is_none());
}

#[test]
fn checks_supplied_indices_before_modifying_rows() {
    let mut rows = [vec![(0, 1.)], vec![(1, 2.)]];
    let orig = rows.clone();
    assert_eq!(
        odrv(&mut rows, &mut [0, 1], &mut [0, 0], 20, 5),
        Err(OrderingError::InvalidPermutation)
    );
    assert_eq!(orig, rows);
    rows[0].push((0, 2.));
    assert_eq!(
        odrv(&mut rows, &mut [0, 1], &mut [0, 1], 20, 1),
        Err(OrderingError::InvalidStructure)
    );
}
