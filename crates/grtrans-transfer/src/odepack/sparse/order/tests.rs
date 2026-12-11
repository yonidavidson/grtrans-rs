use super::{inverse_permutation, minimum_degree_with_limit, Graph};
use std::str::Lines;

fn row(lines: &mut Lines<'_>, label: &str) -> Vec<isize> {
    let mut fields = lines.next().unwrap().split_whitespace();
    assert_eq!(fields.next(), Some(label));
    fields.map(|x| x.parse().unwrap()).collect()
}

fn state(graph: &Graph) -> Vec<isize> {
    graph.vertex[1..]
        .iter()
        .chain(&graph.link[1..])
        .chain(&graph.head[1..])
        .map(|&x| x as isize)
        .chain(graph.last[1..].iter().copied())
        .chain(graph.next[1..].iter().copied())
        .chain(graph.mark[1..].iter().copied())
        .collect()
}

#[test]
fn minimum_degree_matches_each_native_phase_and_workspace_flag() {
    let fixture = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../reference/fixtures/fortran/minimum_degree.txt"
    ));
    for case in fixture.split("case ").skip(1) {
        let mut lines = case.lines();
        let name = lines.next().unwrap();
        let ia = row(&mut lines, "ia");
        let ja = row(&mut lines, "ja");
        let columns: Vec<Vec<usize>> = ia
            .windows(2)
            .map(|pair| {
                ja[pair[0] as usize - 1..pair[1] as usize - 1]
                    .iter()
                    .map(|&j| j as usize - 1)
                    .collect()
            })
            .collect();
        let n = columns.len();
        let flags = row(&mut lines, "flags");
        let from_native = |values: Vec<isize>| {
            values
                .into_iter()
                .map(|j| j as usize - 1)
                .collect::<Vec<_>>()
        };
        let order = from_native(row(&mut lines, "order"));
        let inverse = from_native(row(&mut lines, "inverse"));
        assert_eq!(inverse_permutation(&order, n), Some(inverse));
        for (max, flag) in flags.into_iter().enumerate() {
            let result = minimum_degree_with_limit(&columns, max);
            if flag == 0 {
                assert_eq!(result.as_ref(), Ok(&order), "case {name}, max {max}");
            } else {
                assert_eq!(result, Err(flag as usize), "case {name}, max {max}");
            }
        }
        let mut graph = Graph::from_columns(&columns, usize::MAX).unwrap();
        assert_eq!(state(&graph), row(&mut lines, "mdi"), "case {name}");
        let (mut minimum, mut number, mut tag) = (1, 0, 0);
        while number < n {
            let element = graph.select_minimum(&mut minimum, &mut number, &mut tag);
            assert_eq!(
                row(&mut lines, "select"),
                [element as isize, minimum as isize, number as isize, tag]
            );
            let tail = graph.boundary(element);
            assert_eq!(row(&mut lines, "tail"), [tail as isize]);
            assert_eq!(
                state(&graph),
                row(&mut lines, "mdm"),
                "case {name}, element {element}"
            );
            let tail = graph.purge(element, tail, &mut number);
            assert_eq!(row(&mut lines, "purge"), [number as isize, tail as isize]);
            assert_eq!(
                state(&graph),
                row(&mut lines, "mdp"),
                "case {name}, element {element}"
            );
            graph.update_degrees(element, &mut minimum);
            assert_eq!(row(&mut lines, "minimum"), [minimum as isize]);
            assert_eq!(
                state(&graph),
                row(&mut lines, "mdu"),
                "case {name}, element {element}"
            );
        }
        assert!(lines.next().is_none());
    }
}
