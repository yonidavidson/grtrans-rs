//! Direct coefficient calls on prepopulated input/output buffers.
use grtrans_physics::emissivity::{interpemis, interpemis_noabs_into};
use grtrans_physics::polsynch::brememis_heroic_into;

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect()
}

#[test]
fn both_tabulated_interfaces_preserve_the_other_coefficients() {
    let nu = [2., 3., 20., 199., 200., 2000., 4000.];
    let frequency = [2., 20., 200., 2000.];
    let j: Vec<_> = (1..=28)
        .map(|i| f64::from(i * i % 13 - 2) * 1e-17)
        .collect();
    let a: Vec<_> = (1..=28)
        .map(|i| f64::from(i * 11 % 17 - 3) * 3e-22)
        .collect();
    for fixture in [
        include_str!("../../../reference/fixtures/fortran/emission_tables.txt"),
        include_str!("../../../reference/fixtures/fortran/emission_tables_old.txt"),
    ] {
        let mut rows = fixture.lines();
        let mut max_rel = 0f64;
        for emission_only in [false, true] {
            let mut out: [[f64; 11]; 7] = std::array::from_fn(|i| {
                std::array::from_fn(|k| -100. * (k + 1) as f64 - (i + 1) as f64)
            });
            if emission_only {
                interpemis_noabs_into(&nu, &frequency, &j, &mut out);
            } else {
                interpemis(&nu, &frequency, &j, &a, &mut out);
            }
            for row in out {
                let expected = numbers(rows.next().unwrap());
                assert_eq!(expected.len(), 11);
                for (k, (actual, reference)) in row.into_iter().zip(expected).enumerate() {
                    if reference.is_infinite()
                        || reference == 0.
                        || (k != 0 && (k != 4 || emission_only))
                    {
                        assert_eq!(actual, reference);
                    } else {
                        let rel = ((actual - reference) / reference).abs();
                        max_rel = max_rel.max(rel);
                        assert!(rel <= 5e-7, "{actual:e} vs {reference:e}");
                    }
                }
            }
        }
        assert!(rows.next().is_none());
        println!("Table interpolation max relative error {max_rel:e}");
    }
}

#[test]
fn heroic_absorption_and_emission_at_branch_boundaries() {
    let data = include_str!("../../../reference/fixtures/fortran/brems_heroic.txt");
    let mut max_rel = 0f64;
    for line in data.lines() {
        let row = numbers(line);
        let mut out = [std::array::from_fn(|k| -200.0 * (k + 1) as f64)];
        brememis_heroic_into(&row[..1], &row[1..2], &row[2..3], &mut out);
        assert_eq!(row.len(), 14);
        for (k, (&actual, &reference)) in out[0].iter().zip(&row[3..]).enumerate() {
            if reference == 0. || (k != 0 && k != 4) {
                assert_eq!(actual, reference);
            } else {
                let rel = ((actual - reference) / reference).abs();
                max_rel = max_rel.max(rel);
                assert!(
                    rel <= 3e-14,
                    "nu={} {actual:e} vs {reference:e} rel={rel:e}",
                    row[0]
                );
            }
        }
    }
    assert_eq!(data.lines().count(), 12);
    println!("HEROIC max relative error {max_rel:e}");
}

#[test]
fn electron_bin_centers_and_widths_match_the_native_grid() {
    use grtrans_physics::binned::GammaBins;
    let fixture = include_str!("../../../reference/fixtures/fortran/emission_bins.txt");
    let mut worst_center = 0f64;
    let mut worst_width = 0f64;
    for line in fixture.lines() {
        let (count, fields) = line.split_once(' ').unwrap();
        let count = count.parse::<usize>().unwrap();
        let row = numbers(fields);
        let bins = GammaBins::new(row[0], row[1], count).unwrap();
        assert_eq!(row.len(), 2 + 2 * count);
        assert_eq!(bins.centers_and_widths().len(), count);
        for (i, &(center, width)) in bins.centers_and_widths().iter().enumerate() {
            let expected_center = row[2 + i];
            let expected_width = row[2 + count + i];
            let center_error = (center - expected_center).abs() / expected_center;
            // Width is the difference of two edges near this Lorentz factor.
            let width_error = (width - expected_width).abs() / expected_center;
            assert!(center_error < 5e-14 && width_error < 5e-14);
            assert!(width > 0.);
            worst_center = worst_center.max(center_error);
            worst_width = worst_width.max(width_error);
        }
    }
    assert_eq!(fixture.lines().count(), 6);
    println!("Bin error relative to center, midpoint {worst_center:e}, width {worst_width:e}");
}
