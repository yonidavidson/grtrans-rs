use grtrans_transfer::odepack::{adjlr, nsfc, OrderingError, SparseInputError, YaleIndices};

#[test]
fn compressed_indices_and_storage_flags_match_nsfc() {
    let fixture = include_str!("../../../reference/fixtures/fortran/sparse_symbolic.txt");
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let seed = lines.next().unwrap();
        let mut read = |label: &str| {
            let mut tokens = lines.next().unwrap().split_whitespace();
            assert_eq!(tokens.next(), Some(label));
            tokens
                .map(|s| s.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        };
        let zero_based = |v: Vec<usize>| v.into_iter().map(|x| x - 1).collect::<Vec<_>>();
        let order = zero_based(read("order"));
        let inverse = zero_based(read("inverse"));
        let offsets = zero_based(read("ia"));
        let ja = zero_based(read("ja"));
        let rows: Vec<_> = offsets
            .windows(2)
            .map(|w| ja[w[0]..w[1]].to_vec())
            .collect();
        let factor = |l, u| nsfc(&rows, &order, &inverse, l, u);
        let code = read("status")[0];
        let result = factor(196, 196);
        if code != 0 {
            assert_eq!(
                result.unwrap_err(),
                OrderingError::NativeFlag(code),
                "case {seed}"
            );
            continue;
        }
        let (lower, upper) = result.unwrap();
        let mut isp = Vec::new();
        for (actual, [ptr, idx, start]) in
            [(lower, ["il", "jl", "ijl"]), (upper, ["iu", "ju", "iju"])]
        {
            isp.extend(
                actual
                    .pointers
                    .iter()
                    .chain(&actual.starts)
                    .map(|&x| x as i32),
            );
            assert_eq!(
                actual,
                YaleIndices {
                    pointers: read(ptr),
                    indices: read(idx),
                    starts: read(start)
                },
                "case {seed}, {ptr}"
            );
        }
        assert_eq!(
            adjlr(order.len(), &isp),
            Ok(read("adjlr")[0]),
            "case {seed}"
        );
        for line in lines {
            let (_, values) = line.split_once(' ').unwrap();
            let values: Vec<usize> = values
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            let [l, u, code] = values[..] else {
                panic!("invalid limit row")
            };
            let err = factor(l, u).err();
            assert_eq!(
                err,
                (code != 0).then_some(OrderingError::NativeFlag(code)),
                "case {seed}, capacities {l}/{u}"
            );
        }
    }
}

#[test]
fn workspace_adjustment_rejects_incomplete_or_invalid_factors() {
    assert_eq!(
        adjlr(2, &[1; 9]),
        Err(SparseInputError::Short {
            supplied: 9,
            required: 10
        })
    );
    for prefix in [[2, 1, 0, 1, 1, 0], [1, 2, -1, 1, 1, 0], [1, 1, 0, 0, 1, 0]] {
        assert_eq!(adjlr(1, &prefix), Err(SparseInputError::InvalidInput));
    }
    for n in [0, usize::MAX] {
        assert_eq!(adjlr(n, &[]), Err(SparseInputError::InvalidInput));
    }
}
