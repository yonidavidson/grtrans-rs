use grtrans_core::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, load_koral3d_binned_series, FluidArgs, LoadedFluid,
};
use std::f64::consts::PI;
use std::io::{BufWriter, Write};
use std::path::Path;

fn write_snapshot(dir: &Path, index: i32) {
    let file = std::fs::File::create(dir.join(format!("dump{index:04}"))).unwrap();
    let mut file = BufWriter::new(file);
    let header = format!("{} 4 8 4 0.5 1 0 0.5 0 0 1\n3 2 4096\n", index * 20);
    std::fs::write(dir.join("header"), &header).unwrap();
    write!(file, "{header}").unwrap();
    for k in 1..=4 {
        let phi = -PI + (k as f64 - 0.5) * 2. * PI / 4.;
        for i in 1..=4 {
            let radius = 2_f64.powi(i);
            for j in 1..=8 {
                let x2 = (j as f64 - 0.5) / 8.;
                let theta = 0.5 * PI * (1. + (0.5 * PI * (x2 - 0.5)).tan());
                let mut row = [0.; 45];
                row[3..9].copy_from_slice(&[radius.ln(), x2, phi, radius, theta, phi]);
                row[9] = 2. + 0.1 * j as f64;
                row[11..15].copy_from_slice(&[
                    1.2,
                    -0.01 * i as f64,
                    0.0001 * j as f64,
                    0.002 * k as f64,
                ]);
                row[15] = 1.;
                row[24..28].copy_from_slice(&[
                    0.01,
                    0.1 * i as f64,
                    0.006 * j as f64,
                    0.002 * k as f64,
                ]);
                row[31] = 2.;
                row[32] = 1e10;
                let delta = f64::from((index - 40).max(0));
                row[9] += delta / 2.;
                row[11] += delta / 32.;
                for field in &mut row[24..28] {
                    *field *= 1. + delta / 16.;
                }
                row[31] += delta / 4.;
                row[32] *= 1. + delta / 8.;
                for l in 1..=3 {
                    row[41 + l] =
                        (1000 * (index - 38) + 300 * k + 20 * i + 3 * j + l as i32 * l as i32)
                            as f64;
                }
                for value in row {
                    write!(file, "{value:.17e} ").unwrap();
                }
                writeln!(file).unwrap();
            }
        }
    }
}

#[test]
fn nonthermal_volume_matches_native_standalone_sampler() {
    let dir = std::env::temp_dir().join(format!("grtrans-koral-volume-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    for index in 39..=46 {
        write_snapshot(&dir, index);
    }
    let args = FluidArgs {
        hfile: dir.join("header").display().to_string(),
        dfile: dir.join("dump").display().to_string(),
        nt: 2,
        indf: 40,
        scalefac: 1.75,
        ..Default::default()
    };
    let mut model = load_koral3d_binned_series(&args, 0.5).unwrap();
    std::fs::remove_file(dir.join("dump0039")).unwrap();
    std::fs::remove_file(dir.join("dump0040")).unwrap();
    let initial = include_str!("../../../reference/fixtures/fortran/koral_volume_electrons.txt");
    let window = include_str!("../../../reference/fixtures/fortran/koral_volume_window.txt");
    let mut initial_lines = initial.lines();
    let mut lines = window.lines();
    let header = lines.next().unwrap();
    assert_eq!(initial_lines.next().unwrap(), header);
    let metadata = fields(header);
    let mut worst = 0_f64;
    for (stage, newest) in [40, 40, 41, 43, 46].into_iter().enumerate() {
        let clock = fields(lines.next().unwrap());
        assert_eq!(clock[..2], [stage as f64, f64::from(newest)]);
        if stage > 0 {
            model.advance(clock[2]).unwrap();
        }
        let rows: Vec<_> = lines
            .by_ref()
            .take(12)
            .map(|line| {
                if stage == 0 {
                    assert_eq!(initial_lines.next().unwrap(), line);
                }
                fields(line)
            })
            .collect();
        assert_eq!(rows.len(), 12);
        worst = worst.max(compare_samples(&mut model, &metadata, &rows));
    }
    assert!(initial_lines.next().is_none() && lines.next().is_none());
    std::fs::remove_dir_all(dir).unwrap();
    eprintln!("maximum scaled sample difference {worst:e}");
}

fn fields(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|value| value.parse().unwrap())
        .collect()
}

fn compare_samples(model: &mut LoadedFluid, metadata: &[f64], rows: &[Vec<f64>]) -> f64 {
    let points: Vec<_> = rows
        .iter()
        .map(|v| FourVector::flat(v[..4].try_into().unwrap()))
        .collect();
    let mut fluid = initialize_fluid_model(model, points.len());
    get_fluid_vars(model, &points, &[], 0.5, &mut fluid);
    assert_eq!(
        [
            fluid.nrelbin as f64,
            fluid.bingammamin.into(),
            fluid.bingammamax.into()
        ],
        metadata
    );
    let mut worst = 0_f64;
    for (i, v) in rows.iter().enumerate() {
        let actual = [fluid.rho[i], fluid.p[i], fluid.be[i]]
            .into_iter()
            .chain(fluid.nnth[i * 3..i * 3 + 3].iter().copied())
            .chain([fluid.bmag[i]])
            .map(f64::from)
            .chain(fluid.u[i].data)
            .chain(fluid.b[i].data)
            .chain(fluid.u[i].metric.0)
            .chain(fluid.b[i].metric.0);
        assert_eq!(v.len(), 39);
        for (actual, &expected) in actual.zip(&v[4..]) {
            let error = (actual - expected).abs() / expected.abs().max(1.);
            assert!(error < 2e-6, "sample {i}: {actual} vs {expected}");
            worst = worst.max(error);
        }
    }
    worst
}
