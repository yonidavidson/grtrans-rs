use grtrans_transfer::odepack::{OrderingError, YaleDriver};

fn values<T: std::str::FromStr>(row: &str, key: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    let mut tokens = row.split_whitespace();
    assert_eq!(tokens.next(), Some(key));
    tokens.map(|s| s.parse().unwrap()).collect()
}

#[test]
fn original_cdrv_work_limits_errors_and_continuation() {
    let fixture = include_str!("../../../reference/fixtures/fortran/yale_driver.txt");
    let mut worst = 0_f64;
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let seed = lines.next().unwrap();
        let mut indices = |key| {
            values::<usize>(lines.next().unwrap(), key)
                .into_iter()
                .map(|x| x - 1)
                .collect::<Vec<_>>()
        };
        let r = indices("r");
        let c = indices("c");
        let ia = indices("ia");
        let ja = indices("ja");
        let a = values::<f64>(lines.next().unwrap(), "a");
        let matrix: Vec<Vec<_>> = ia
            .windows(2)
            .map(|pair| (pair[0]..pair[1]).map(|j| (ja[j], a[j])).collect())
            .collect();
        let mut rhs = values::<f64>(lines.next().unwrap(), "rhs");
        let mut driver = YaleDriver::new(&r, &c).unwrap();
        let mut rows = matrix.clone();
        while let Some(row) = lines.next() {
            let (kind, _) = row.split_once(' ').unwrap();
            let controls = values::<i64>(row, kind);
            let [path, words, esp, flag] = controls[..] else {
                panic!("invalid fixture")
            };
            if kind == "probe" {
                let mut probe = YaleDriver::new(&r, &c).unwrap();
                let result = probe.run(path as i32, &mut matrix.clone(), &rhs, words as usize);
                assert_eq!(probe.excess(), Some(esp), "{seed} {row}");
                assert_eq!(
                    result.err(),
                    (flag != 0).then_some(OrderingError::NativeFlag(flag as usize)),
                    "{seed} {row}"
                );
            } else {
                assert_eq!(kind, "reuse");
                if path == 1 {
                    for (_, v) in rows.iter_mut().flatten() {
                        *v *= 1.25;
                    }
                }
                let result = driver
                    .run(path as i32, &mut rows, &rhs, words as usize)
                    .unwrap();
                assert_eq!(driver.excess(), Some(esp));
                if path == 5 {
                    assert!(result.is_none());
                } else {
                    let reference = values::<f64>(lines.next().unwrap(), "solution");
                    let x = result.unwrap();
                    assert_eq!(x.len(), reference.len());
                    for (v, want) in x.into_iter().zip(reference) {
                        assert!(v.is_finite());
                        worst = worst.max((v - want).abs());
                    }
                }
                for v in &mut rhs {
                    *v += 0.25;
                }
            }
        }
    }
    eprintln!("CDRV: maximum absolute solution error {worst:e}");
    assert!(worst < 3e-14);
}

#[test]
fn failed_numeric_refactor_invalidates_old_solution() {
    let mut drv = YaleDriver::new(&[0, 1], &[0, 1]).unwrap();
    let mut matrix = [vec![(0, 1.)], vec![(1, 1.)]];
    assert_eq!(
        drv.run(0, &mut matrix, &[], 0),
        Err(OrderingError::NativeFlag(23))
    );
    assert_eq!(drv.excess(), None);
    let rhs = [2., 3.];
    assert_eq!(
        drv.run(4, &mut matrix, &rhs, 100),
        Err(OrderingError::InvalidStructure)
    );
    assert_eq!(drv.run(1, &mut matrix, &rhs, 100).unwrap().unwrap(), rhs);
    matrix[1][0].1 = 0.;
    assert_eq!(
        drv.run(2, &mut matrix, &rhs, 100),
        Err(OrderingError::NativeFlag(18))
    );
    assert_eq!(
        drv.run(3, &mut matrix, &rhs, 100),
        Err(OrderingError::InvalidStructure)
    );
    matrix[1][0].1 = 2.;
    assert_eq!(
        drv.run(2, &mut matrix, &rhs, 100).unwrap().unwrap(),
        [2., 1.5]
    );
}
