//! Replay defined output from the historical and active Fortran emissivity modules.
use grtrans_core::math::tsum;
use grtrans_physics::{
    emissivity::{
        interpemis, invariant_emis, invariant_emis_g2, lambda, polsynchemis_wrapper, rotate_emis,
        Emis, PlasmaInputs,
    },
    polsynch::brememis_gray,
};

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

fn compare(label: &str, actual: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(actual.len(), expected.len());
    for (&a, &b) in actual.iter().zip(expected) {
        assert!(
            (a - b).abs() <= tolerance * b.abs().max(1e-300),
            "{label}: {a:e} vs {b:e}"
        );
    }
}

#[test]
fn matches_historical_emission_and_frame_changes() {
    let mut fixture =
        include_str!("../../../reference/fixtures/fortran/emis_historical.txt").lines();
    let nu = [2e10, 1e11, 3e11];
    let freq = [1e10, 1e11, 1e12];
    let g = [0.5, 0.875, 1.3];
    let temp = [8e10, 2e11, 3e11];
    let dens = [1e6, 3e6, 5e6];
    let table: Vec<_> = (1..=3)
        .flat_map(|i| [1., 2., 6.].map(|v| v * f64::from(i)))
        .collect();
    for _ in 0..12 {
        let mut header = fixture.next().unwrap().split_whitespace();
        let name = header.next().unwrap();
        let mut e = Emis::select(name);
        assert_eq!(
            vec![e.type_, e.neq as i32, e.nk as i32],
            header
                .map(|v| v.parse::<i32>().unwrap())
                .collect::<Vec<_>>()
        );
        e.initialize(3, &g, &[0.3, 0.9, 1.2], &[0.2, 0.5, 0.8]);
        e.assign_historical_plasma(PlasmaInputs {
            density: &dens,
            nonthermal_density: &dens.map(|v| v * 0.12),
            field: &[5., 20., 40.],
            temperature: &temp,
            frequencies: freq.to_vec(),
            spectral_flux: table.clone(),
            ..Default::default()
        });
        match name {
            "POLSYNCHTH" => e.apply_historical_temperature_ratio(&[0.3, 0.6, 0.8]),
            "POLSYNCHPL" | "SYNCHPL" => e.set_synchpl_model(3., &[3., 4., 5.], 1e5),
            _ => {}
        }
        e.calc_emissivity(&nu);
        for i in 0..3 {
            let mut row = e.j[i * e.neq..(i + 1) * e.neq].to_vec();
            if name.starts_with("INTERP") {
                row.truncate(1);
            } else {
                row.extend_from_slice(&e.kcoef[i * e.nk..(i + 1) * e.nk]);
            }
            compare(name, &row, &numbers(fixture.next().unwrap()), 1e-7);
        }
        if matches!(name, "POLSYNCHTH" | "POLSYNCHPL" | "SYNCHPL") {
            e.j.fill(-12.);
            e.kcoef.fill(-17.);
            polsynchemis_wrapper(&nu, &mut e).unwrap();
            for (j, k) in e.j.chunks_exact(e.neq).zip(e.kcoef.chunks_exact(e.nk)) {
                let actual: Vec<_> = j.iter().chain(k).copied().collect();
                compare(
                    "historical synchrotron wrapper",
                    &actual,
                    &numbers(fixture.next().unwrap()),
                    1e-7,
                );
            }
        }
        if name == "POLSYNCHTH" {
            rotate_emis(&mut e, &[0.6, -0.6, 0.], &[0.8, 0.8, 1.]);
            invariant_emis_g2(&mut e, &g);
            invariant_emis(&mut e, &g, 3);
            let alpha: Vec<_> = e.kcoef.chunks_exact(e.nk).map(|k| k[0].abs()).collect();
            let tau = tsum(&[0., 0.2, 0.7], &alpha);
            for (i, depth) in tau.into_iter().enumerate() {
                let mut row = e.j[i * 4..i * 4 + 4].to_vec();
                row.extend_from_slice(&e.kcoef[i * 7..i * 7 + 7]);
                row.push(depth);
                compare(
                    "rotated frame",
                    &row,
                    &numbers(fixture.next().unwrap()),
                    1e-7,
                );
            }
        }
        e.j.fill(-3.);
        e.kcoef.fill(7.);
        lambda(&mut e);
        for (j, k) in e.j.chunks_exact(e.neq).zip(e.kcoef.chunks_exact(e.nk)) {
            let actual: Vec<_> = j.iter().chain(k).copied().collect();
            assert_eq!(actual, numbers(fixture.next().unwrap()));
        }
    }
    let absorption: Vec<_> = table.iter().map(|&v| v * v * 1e-4).collect();
    let mut out = [[42.; 11]; 3];
    interpemis(&nu, &freq, &table, &absorption, &mut out);
    for row in out {
        compare("table", &row, &numbers(fixture.next().unwrap()), 5e-7);
    }
    assert!(fixture.next().is_none());
}

#[test]
fn matches_gray_free_free_on_all_five_gaunt_branches() {
    let reference = include_str!("../../../reference/fixtures/fortran/brems_gray.txt");
    let mut lines = reference.lines();
    for line in lines.by_ref().take(6) {
        let row = numbers(line);
        let mut out = [[42.; 11]];
        brememis_gray(&row[..1], &row[1..2], &row[2..3], &mut out);
        compare("GRay", &out[0], &row[3..], 1e-7);
    }
    for line in lines {
        let (name, fields) = line.split_once(' ').unwrap();
        let e = Emis::select(name);
        let actual = [e.type_ as f64, e.neq as f64, e.nk as f64];
        assert_eq!(actual.as_slice(), numbers(fields));
    }
}
