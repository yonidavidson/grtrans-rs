#![allow(clippy::needless_range_loop)]
//! HARM fluid model validated against the Fortran fixture.
use grtrans_core::four_vector::FourVector;
use grtrans_physics::fluid::{get_fluid_vars, initialize_fluid_model, LoadedFluid, ModelState};
use grtrans_physics::models::harm::{harm_vals, initialize_harm_model};

const FIXTURE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../reference/fixtures/fortran/test_harm_fluid.txt"
);

#[test]
fn harm_fluid_matches_fortran() {
    let dump = format!(
        "{}/../../reference/fixtures/harm/dump040",
        env!("CARGO_MANIFEST_DIR")
    );
    let data = initialize_harm_model(std::path::Path::new(&dump));
    let text = std::fs::read_to_string(FIXTURE).expect("harm fluid fixture missing");
    let mut rows: Vec<[f64; 14]> = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() != 14 {
            continue;
        }
        let mut a = [0.0f64; 14];
        let mut ok = true;
        for (i, t) in toks.iter().enumerate() {
            match t.replace(['d', 'D'], "e").parse::<f64>() {
                Ok(v) => a[i] = v,
                Err(_) => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            rows.push(a);
        }
    }
    assert_eq!(rows.len(), 12 * 12);
    let nr = 12usize;
    let nth = 12usize;
    let mut rgrid = [0.0f64; 12];
    let mut thgrid = [0.0f64; 12];
    for i in 0..nr {
        // descending (matches the fixture driver)
        rgrid[i] = 39.0f64 * (-(i as f64) / ((nr - 1) as f64) * (39.0f64 / 1.5f64).ln()).exp();
    }
    for k in 0..nth {
        thgrid[k] = 0.05f64 + (3.0f64 - 0.05f64) * (k as f64) / ((nth - 1) as f64);
    }
    let mut pts = Vec::with_capacity(nr * nth);
    for k in 0..nth {
        for i in 0..nr {
            pts.push(FourVector::flat([0.0, rgrid[i], thgrid[k], 0.0]));
        }
    }
    let (rho, p, bmag, u, b) = harm_vals(&data, &pts, 0.9375);
    let mut loaded = LoadedFluid {
        name: "HARM".to_owned(),
        state: ModelState::Harm(data.into()),
    };
    let mut fluid = initialize_fluid_model(&loaded, pts.len());
    get_fluid_vars(&mut loaded, &pts, &[], 0.9375, &mut fluid);
    assert_eq!(fluid.rho, rho);
    assert_eq!(fluid.p, p);
    assert_eq!(fluid.bmag, bmag);
    assert_eq!(fluid.u, u);
    assert_eq!(fluid.b, b);
    let mut worst = 0.0f64;
    let mut desc = String::new();
    for (n, row) in rows.iter().enumerate() {
        let checks: [(&str, f64, f64); 12] = [
            ("rho", rho[n] as f64, row[0]),
            ("p", p[n] as f64, row[1]),
            ("bmag", bmag[n] as f64, row[2]),
            ("bb", b[n].dot(&b[n]), row[3]),
            ("u0", u[n].data[0], row[4]),
            ("u1", u[n].data[1], row[5]),
            ("u2", u[n].data[2], row[6]),
            ("u3", u[n].data[3], row[7]),
            ("b0", b[n].data[0], row[8]),
            ("b1", b[n].data[1], row[9]),
            ("b2", b[n].data[2], row[10]),
            ("b3", b[n].data[3], row[11]),
        ];
        for (name, a, bb) in checks {
            assert!(
                a.is_finite() && bb.is_finite(),
                "row {n} {name}: {a} vs {bb}"
            );
            let scale = row[0].abs().max(1.0);
            let e = (a - bb).abs() / scale;
            if e > worst {
                worst = e;
                desc = format!(
                    "row {n} {name}: rust {a:e} fort {bb:e} (r={}, th={})",
                    row[12], row[13]
                );
            }
        }
    }
    println!("HARM fluid worst abs error (scaled): {worst:e} ({desc})");
    assert!(worst < 1e-4, "worst {worst:e}: {desc}");
}

#[test]
fn distributed_harm_header_and_stored_fields() {
    use grtrans_physics::models::harm::Header;
    use std::fs::File;
    use std::io::BufReader;
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../reference/fixtures/harm/dump040");
    let mut rows = include_str!("../../../reference/fixtures/fortran/harm_snapshot.txt")
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        });
    let header = Header::read(&mut BufReader::new(File::open(&path).unwrap())).unwrap();
    let expected = rows.next().unwrap();
    assert_eq!([header.nx1 as f64, header.nx2 as f64], expected[..2]);
    assert_eq!(
        [
            header.start[0],
            header.start[1],
            header.spacing[0],
            header.spacing[1],
            header.asim,
            header.gam,
            header.h
        ]
        .map(f64::from),
        expected[2..]
    );
    assert_eq!(header.time, rows.next().unwrap()[0]);
    let data = initialize_harm_model(&path);
    assert_eq!(data.time, header.time);
    let mut max = 0_f64;
    let mut count = 0;
    for row in rows {
        let i = row[0] as usize - 1;
        for (array, &reference) in [
            &data.x1_arr,
            &data.x2_arr,
            &data.r_arr,
            &data.th_arr,
            &data.rho_arr,
            &data.p_arr,
            &data.u0_arr,
            &data.vrl_arr,
            &data.vtl_arr,
            &data.vpl_arr,
            &data.b0_arr,
            &data.br_arr,
            &data.bth_arr,
            &data.bph_arr,
        ]
        .iter()
        .zip(&row[1..])
        {
            let value = f64::from(array[i]);
            let error = (value - reference).abs() / (1. + reference.abs());
            assert!(error < 3e-7, "cell {i}: {value} vs {reference}");
            max = max.max(error);
            count += 1;
        }
    }
    assert_eq!(count, 168);
    eprintln!("largest stored HARM field difference {max:e}");
}
