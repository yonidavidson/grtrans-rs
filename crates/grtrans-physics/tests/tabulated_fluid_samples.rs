use std::path::Path;

use grtrans_core::four_vector::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, try_load_fluid_model, FluidArgs,
};

#[test]
fn disk_and_jet_fluid_samples_match_the_original_model_routines() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures");
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/tabulated_fluid_samples.txt").lines();
    let mut cases = 0;
    let mut disk_polarization_metric_error = 0.0f64;
    let mut largest = [[0f64; 4]; 3];
    while let Some(header) = lines.next() {
        let mut parts = header.split_whitespace();
        let name = parts.next().unwrap();
        let id: i32 = parts.next().unwrap().parse().unwrap();
        let spin = parts.next().unwrap().parse::<f64>().unwrap();
        let file = if name == "FFJET" {
            "fortran/ffjet_little.dat"
        } else {
            "numdisk/phatdiskm8st25.bin"
        };
        let args = FluidArgs {
            mbh: 12.5,
            mdot: 0.072,
            rin: -1.,
            rout: 1e8,
            tscl: 1.23,
            rscl: 0.875,
            nw: 23,
            nfreq_tab: 5,
            nr: 20,
            rmax: 170.,
            wmin: 0.002,
            wmax: 600.,
            fmin: 2.4e14,
            fmax: 8.8e17,
            sigt: 0.32,
            fcol: 1.8,
            dfile: data.join(file).to_str().unwrap().into(),
            ..Default::default()
        };
        let rows: Vec<Vec<f64>> = lines
            .by_ref()
            .take(6)
            .map(|line| {
                line.split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect()
            })
            .collect();
        let x: Vec<_> = rows
            .iter()
            .map(|r| FourVector::flat(r[..4].try_into().unwrap()))
            .collect();
        let k: Vec<_> = (1..=6)
            .map(|i| FourVector::flat([1.5, 0.3, 0.01 * f64::from(i), -0.032]))
            .collect();
        let mut loaded = try_load_fluid_model(name, spin, &args).unwrap();
        let mut fluid = initialize_fluid_model(&loaded, x.len());
        assert_eq!(fluid.model, id);
        get_fluid_vars(&mut loaded, &x, &k, spin, &mut fluid);
        for (i, row) in rows.iter().enumerate() {
            let mut values = [0.; 36];
            if name != "PHATDISK" {
                values[0] = f64::from(fluid.rho[i]);
            }
            if name == "FFJET" {
                values[1] = f64::from(fluid.p[i]);
                values[2] = f64::from(fluid.bmag[i]);
            }
            values[3..7].copy_from_slice(&fluid.u[i].data);
            values[7..11].copy_from_slice(&fluid.b[i].data);
            values[11..21].copy_from_slice(&fluid.u[i].metric.0);
            values[21..31].copy_from_slice(&fluid.b[i].metric.0);
            if name == "PHATDISK" {
                assert_eq!(fluid.nfreq, 5);
                for (value, sample) in values[31..].iter_mut().zip(&fluid.fnu[5 * i..5 * i + 5]) {
                    *value = f64::from(*sample);
                }
            }
            assert_eq!(row.len(), 4 + values.len());
            for (field, (&actual, &expected)) in values.iter().zip(&row[4..]).enumerate() {
                let group = match field {
                    0..=2 => 0,
                    3..=10 => 1,
                    11..=30 => 2,
                    _ => 3,
                };
                let scale = if group == 3 {
                    expected.abs().max(1e-35)
                } else {
                    expected.abs().max(1.)
                };
                let error = (actual - expected).abs() / scale;
                if matches!(name, "NUMDISK" | "PHATDISK") && (21..31).contains(&field) {
                    disk_polarization_metric_error = disk_polarization_metric_error.max(error);
                    assert!(
                        error < 3e-14,
                        "{name} polarization metric field {field}: {actual} vs {expected}"
                    );
                }
                largest[cases % 3][group] = largest[cases % 3][group].max(error);
                let tolerance = if group == 3 { 1e-5 } else { 2e-6 };
                assert!(
                    error < tolerance,
                    "{name} spin {spin}, sample {i}, field {field}: {actual:e} vs {expected:e}"
                );
            }
        }
        cases += 1;
    }
    assert_eq!(cases, 9);
    println!("Disk polarization metric maximum scaled error {disk_polarization_metric_error:e}");
    println!("Maximum errors in primitives, four-vectors, metrics and spectrum for NUMDISK, PHATDISK and FFJET: {largest:?}");
}
