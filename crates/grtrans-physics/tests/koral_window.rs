use grtrans_core::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, try_load_fluid_model, FluidArgs,
};
use std::f64::consts::PI;
use std::io::{BufWriter, Write};
use std::path::Path;

fn write_snapshot(dir: &Path, index: i32, bins: usize) {
    let mut file =
        BufWriter::new(std::fs::File::create(dir.join(format!("dump{index:03}"))).unwrap());
    let mut header = format!("{} 4 16 0.5 1 0 0.5 0 0 1\n", 20 * index);
    if bins > 0 {
        header.push_str("3 2 4096\n");
    }
    std::fs::write(dir.join("header"), &header).unwrap();
    write!(file, "{header}").unwrap();
    let frame = f64::from(index);
    for i in 1..=4 {
        let r = 2_f64.powi(i);
        let i = f64::from(i);
        for j in 1..=16 {
            let j = f64::from(j);
            let x = (j - 0.5) / 16.;
            let mut row = [0.; 45];
            row[3..7].copy_from_slice(&[
                r.ln(),
                x,
                r,
                0.5 * PI * (1. + (0.5 * PI * (x - 0.5)).tan()),
            ]);
            row[9] = frame + i / 8. + j / 64.;
            row[11..15].copy_from_slice(&[
                1. + frame / 128.,
                -i / 256.,
                j / 65536.,
                frame / 32768.,
            ]);
            row[15] = 1.;
            row[24..28].copy_from_slice(&[frame / 1024., i / 8., j / 256., frame / 2048.]);
            row[32] = frame * 1024. + 16. * i + j;
            for k in 1..=bins {
                row[41 + k] = frame * 128. + 12. * i + j + (k * k) as f64;
            }
            let width = if bins == 0 { 38 } else { 42 + bins };
            for value in &row[..width] {
                write!(file, "{value:.17e} ").unwrap();
            }
            writeln!(file).unwrap();
        }
    }
}

fn numbers(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect()
}

#[test]
fn axisymmetric_samplers_follow_the_native_window() {
    let dir =
        std::env::temp_dir().join(format!("grtrans-koral-axisymmetric-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut lines = include_str!("../../../reference/fixtures/fortran/koral_window.txt").lines();
    let mut worst = 0_f64;
    for (name, bins) in [("KORAL", 0), ("KORALNTH", 3)] {
        for index in 39..=46 {
            write_snapshot(&dir, index, bins);
        }
        let args = FluidArgs {
            hfile: dir.join("header").display().to_string(),
            dfile: dir.join("dump").display().to_string(),
            nt: 2,
            indf: 40,
            scalefac: 1.75,
            ..Default::default()
        };
        let mut model = try_load_fluid_model(name, 0.5, &args).unwrap();
        let metadata = numbers(lines.next().unwrap());
        let mut f = initialize_fluid_model(&model, 8);
        assert_eq!(f.nrelbin, bins);
        if bins > 0 {
            assert_eq!(
                [f.nrelbin as f64, f.bingammamin.into(), f.bingammamax.into()],
                metadata.as_slice()
            );
        }
        assert_eq!(f.nnth.len(), 8 * bins);
        for (stage, index) in [40, 40, 41, 43, 46].into_iter().enumerate() {
            let clock = numbers(lines.next().unwrap());
            assert_eq!(clock[..2], [stage as f64, f64::from(index)]);
            if stage > 0 {
                model.advance(clock[2]).unwrap();
            }
            let rows: Vec<_> = lines.by_ref().take(8).map(numbers).collect();
            assert_eq!(rows.len(), 8);
            let ray: Vec<_> = rows
                .iter()
                .map(|row| FourVector::flat(row[..4].try_into().unwrap()))
                .collect();
            f.nnth.fill(f32::NAN);
            get_fluid_vars(&mut model, &ray, &[], 0.5, &mut f);
            for (i, row) in rows.iter().enumerate() {
                let actual = [f.rho[i], f.p[i], f.bmag[i]]
                    .into_iter()
                    .chain(f.nnth[i * bins..(i + 1) * bins].iter().copied())
                    .map(f64::from)
                    .chain(f.u[i].data)
                    .chain(f.b[i].data)
                    .chain(f.u[i].metric.0);
                assert_eq!(f.u[i].metric, f.b[i].metric);
                assert_eq!(row.len(), 25 + bins);
                for (column, (got, want)) in actual.zip(&row[4..]).enumerate() {
                    let err = (got - want).abs() / want.abs().max(1.);
                    assert!(
                        err < 2e-6,
                        "{name} stage {stage} row {i} field {column}: {got} vs {want}, error {err}"
                    );
                    worst = worst.max(err);
                }
            }
        }
    }
    assert!(lines.next().is_none());
    std::fs::remove_dir_all(dir).unwrap();
    eprintln!("largest scaled difference {worst:e}");
}
