use grtrans_core::four_vector::{FourVector, Metric};
use std::collections::BTreeMap;

type Vectors = [FourVector; 4];

fn input(data: &[f64], metrics: &[f64]) -> Vectors {
    let (points, rest) = data.as_chunks::<4>();
    assert!(rest.is_empty());
    let (metrics, rest) = metrics.as_chunks::<10>();
    assert!(rest.is_empty());
    std::array::from_fn(|i| FourVector::new(points[i], Metric::new(metrics[i])))
}

fn data(v: Vectors) -> Vec<f64> {
    v.into_iter().flat_map(|x| x.data).collect()
}
fn full(v: FourVector) -> Vec<f64> {
    v.data.into_iter().chain(v.metric.0).collect()
}
fn batch(v: Vectors) -> Vec<f64> {
    v.into_iter().flat_map(full).collect()
}
fn from_real(v: FourVector) -> FourVector {
    FourVector::new(narrow(v.data), Metric::from(v.metric.0.map(|k| k as f32)))
}
fn narrow<const N: usize>(v: [f64; N]) -> [f64; N] {
    v.map(|k| f64::from(k as f32))
}
fn dots(a: &Vectors, b: &Vectors) -> Vec<f64> {
    a.iter().zip(b).map(|(a, b)| a.dot(b)).collect()
}

#[test]
fn reproduces_scalar_and_array_overloads_in_both_precisions() {
    let fixture = include_str!("../../../reference/fixtures/fortran/four_vector_operations.txt");
    let mut rows = BTreeMap::new();
    let mut listings = Vec::new();
    for row in fixture.lines() {
        let mut tokens = row.split_whitespace();
        let name = tokens.next().unwrap();
        if name == "[" {
            listings.push(
                tokens
                    .take(4)
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>(),
            );
        } else {
            assert!(rows
                .insert(
                    name,
                    tokens
                        .map(|v| v.parse::<f64>().unwrap())
                        .collect::<Vec<_>>()
                )
                .is_none());
        }
    }
    let x = input(&rows.remove("xd").unwrap(), &rows.remove("xm").unwrap());
    let y = input(&rows.remove("yd").unwrap(), &rows.remove("ym").unwrap());
    let offset = 0.31415926535897;
    let mut check = |name: &str, values: Vec<f64>| {
        let expected = rows.remove(name).unwrap();
        assert_eq!(values.len(), expected.len(), "{name}");
        for (v, reference) in values.into_iter().zip(expected) {
            assert!(
                (v - reference).abs() <= 2e-14 * reference.abs().max(1e-20),
                "{name}: {v} vs {reference}"
            );
        }
    };
    check("add_four_vector", x[0].plus(&y[0]).data.to_vec());
    check("subtract_four_vector", x[0].minus(&y[0]).data.to_vec());
    check("copy_four_vector", x[0].data.to_vec());
    check("lower", x[0].lower().to_vec());
    check("lower_arr", x.iter().flat_map(FourVector::lower).collect());
    check(
        "add_four_vector_arr",
        data(std::array::from_fn(|i| x[i].plus(&y[i]))),
    );
    check(
        "subtract_four_vector_arr",
        data(std::array::from_fn(|i| x[i].minus(&y[i]))),
    );
    check(
        "subtract_four_vector_single_arr",
        data(y.map(|b| x[0].minus(&b))),
    );
    check(
        "subtract_four_vector_arr_single",
        data(x.map(|a| a.minus(&y[0]))),
    );
    check("copy_four_vector_arr", data(x));
    check("dot_four_vector_arr_single", dots(&x, &[y[0]; 4]));
    check("dot_four_vector_single_arr", dots(&[x[0]; 4], &y));
    for name in ["size_four_vector", "four_vector_size"] {
        check(name, vec![x.len() as f64]);
    }
    check("default", full(FourVector::default()));

    for single in [false, true] {
        let convert = |v: f64| if single { f64::from(v as f32) } else { v };
        let real = if single { "real" } else { "double" };
        let suffix = if single { "_real" } else { "" };
        let scalar = convert(offset);
        let normalized = x.map(|v| {
            if single {
                v.normalized_f32()
            } else {
                v.normalized()
            }
        });
        check(
            &format!("normalize_four_vector{suffix}"),
            normalized[0].data.to_vec(),
        );
        check(
            &format!("normalize_four_vector_arr{suffix}"),
            data(normalized),
        );
        for (name, result) in [
            (
                format!("add_{real}_to_four_vector"),
                x.map(|v| v.shifted(scalar)),
            ),
            (format!("subtract_{real}"), x.map(|v| v.shifted(-scalar))),
            (
                format!("{real}_mult_four_vector"),
                x.map(|v| v.scale(scalar)),
            ),
            (
                format!("four_vector_mult_{real}"),
                x.map(|v| v.scale(scalar)),
            ),
        ] {
            check(&name, result[0].data.to_vec());
            check(&format!("{name}_arr"), data(result));
        }
        check(
            &format!("dot_four_vector{suffix}"),
            vec![convert(x[0].dot(&y[0]))],
        );
        check(
            &format!("dot_four_vector_arr{suffix}"),
            dots(&x, &y).into_iter().map(convert).collect(),
        );
        check(
            &format!("four_vector_min_value{suffix}"),
            vec![convert(x[0].data.into_iter().reduce(f64::min).unwrap())],
        );
        check(
            &format!("four_vector_max_value{suffix}"),
            vec![convert(x[0].data.into_iter().reduce(f64::max).unwrap())],
        );
        let scalars = x.map(|v| {
            if single {
                from_real(v)
            } else {
                FourVector::new(v.data, v.metric)
            }
        });
        check(&format!("make_four_vector{suffix}"), full(scalars[0]));
        check(&format!("four_vector{suffix}_"), full(scalars[0]));
        check(&format!("make_four_vector_arr{suffix}"), batch(scalars));
        check(&format!("values{suffix}"), scalars[0].data.to_vec());
        check(&format!("values_arr{suffix}"), data(scalars));
        let mut assigned = x;
        for (v, rhs) in assigned.iter_mut().zip(y) {
            v.data = rhs.data.map(convert);
        }
        check(&format!("assign{suffix}"), full(assigned[0]));
        check(&format!("assign_arr{suffix}"), batch(assigned));
        for v in &mut assigned {
            v.data.fill(scalar);
        }
        check(&format!("equal_{real}"), full(assigned[0]));
        check(&format!("equal_{real}_arr"), batch(assigned));
        let mut metrics = x;
        for (v, rhs) in metrics.iter_mut().zip(y) {
            v.assign_metric(if single {
                Metric::from(rhs.metric.0.map(|k| k as f32))
            } else {
                rhs.metric
            });
        }
        check(&format!("assign_metric{suffix}"), full(metrics[0]));
        check(&format!("assign_metric_arr{suffix}"), batch(metrics));
        let same = metrics[0].metric;
        for v in &mut metrics {
            v.assign_metric(same);
        }
        check(&format!("assign_metric_arr{suffix}_same"), batch(metrics));
    }
    let mut copy = x;
    copy[0].assign_metric(y[0].metric);
    let flag = |v| if v { 1. } else { 0. };
    check(
        "is_equal_to",
        vec![
            flag(x[0].same_components(&copy[0])),
            flag(x[0].same_components(&y[0])),
        ],
    );
    check(
        "is_equal_to_arr",
        vec![
            flag(FourVector::same_component_arrays(&x, &copy)),
            flag(FourVector::same_component_arrays(&x, &y)),
            flag(FourVector::same_component_arrays(&[], &[])),
        ],
    );
    for v in &mut copy {
        v.clear();
    }
    check("delete_four_vector", full(copy[0]));
    check("delete_four_vector_arr", batch(copy));
    assert!(rows.is_empty());
    assert_eq!(listings.len(), 2);
    for (v, expected) in [x[0], y[0]].iter().zip(listings) {
        let display = v.to_string();
        let components: Vec<f64> = display
            .strip_prefix('[')
            .unwrap()
            .strip_suffix(']')
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(components, expected);
    }
}
