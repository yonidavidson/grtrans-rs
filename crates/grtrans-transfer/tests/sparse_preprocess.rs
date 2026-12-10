use grtrans_transfer::odepack::{SparseCorrector, SparsePattern};

fn pattern(n: usize, shape: usize, driver: usize, moss: usize) -> SparsePattern {
    let mut columns = Vec::new();
    for j in 0..n {
        let entry = |i| match shape {
            1 => i == j,
            2 => i == j || i == 0 || i == (2 * (j + 1) + 1) % n,
            3 => true,
            _ => i == 0,
        };
        let mut rows: Vec<usize> = (0..n).filter(|&i| entry(i)).collect();
        // DPREP discovery visits the diagonal first. DPREPI stores the
        // supplied mass first, then Jacobian entries absent from that column.
        if (driver == 1 && moss != 0) || (driver == 2 && (moss == 0 || moss >= 3) && shape != 4) {
            rows.retain(|&i| i != j);
            rows.insert(0, j);
        }
        columns.push(rows);
    }
    if driver == 1 {
        SparsePattern::new(columns)
    } else {
        SparsePattern::from_implicit_columns(columns)
    }
    .unwrap()
}

#[test]
fn real_matrix_workspace_matches_dprep_and_dprepi() {
    let mut probes = 0;
    for line in include_str!("../../../reference/fixtures/fortran/sparse_preprocess.txt").lines() {
        let mut fields = line.split_whitespace().map(|v| v.parse::<i32>().unwrap());
        let [n, shape, driver, miter, moss, first, last, flag, value, edges] =
            std::array::from_fn(|_| fields.next().unwrap());
        let p = pattern(n as usize, shape as usize, driver as usize, moss as usize);
        assert_eq!(p.symmetric_upper_nonzeros(), edges as usize);
        let corrector = if miter == 1 {
            SparseCorrector::Analytic
        } else {
            SparseCorrector::Numerical
        };
        for cap in first..=last {
            let result = if driver == 1 {
                p.dprep_storage(cap as usize, corrector)
            } else {
                p.dprepi_storage(cap as usize, corrector, moss as u8)
            }
            .unwrap();
            let required = if matches!(flag, -1 | -6) {
                cap + value
            } else {
                value
            };
            assert_eq!(
                (result.flag, result.matrix_words),
                (flag, required as usize),
                "{line}, capacity {cap}"
            );
            probes += 1;
        }
    }
    assert_eq!(probes, 3 * 4 * 2 * (3 + 5) * 601);
}
