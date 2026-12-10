use grtrans_core::four_vector::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, try_load_fluid_model, FluidArgs, ModelState,
};
use std::{fs, path::Path, sync::Arc};

fn write_dumps(work: &Path, heated: bool) -> FluidArgs {
    let mut header = [0.; 70];
    header[1..7].copy_from_slice(&[3., 3., 40., 3., 3., 40.]);
    header[18..20].copy_from_slice(&[0.5, 1.5]);
    header[35] = 1.;
    header[37] = if heated { 14. } else { 8. };
    header[39] = f64::from(heated);
    header[46] = 100.;
    header[60] = 1.;
    header[67] = 1.;
    fs::write(work.join("header"), header.map(|v| v.to_string()).join(" ")).unwrap();
    let mut grid = b"grid\n".to_vec();
    for ix in 0..3 {
        for iy in 0..3 {
            for iz in 0..40 {
                let mut g = [0f32; 58];
                let (x, y, z) = (ix as f32, iy as f32, iz as f32 * 0.125);
                g[3..9].copy_from_slice(&[
                    1. + 0.5 * x,
                    -0.75 + 0.75 * y,
                    z,
                    3. + 2. * x,
                    0.5 + y,
                    z,
                ]);
                for start in [9, 25] {
                    g[start] = -1.;
                    for j in [5, 10, 15] {
                        g[start + j] = 1.;
                    }
                }
                g[41] = 1.;
                grid.extend(g.into_iter().flat_map(f32::to_le_bytes));
            }
        }
    }
    fs::write(work.join("grid"), grid).unwrap();
    for index in 39..=48 {
        let frame = index as f32;
        let mut dump = b"dump\n".to_vec();
        for cell in 1..=360 {
            let i = cell as f32;
            let mut row = [0.; 17];
            row[..8].copy_from_slice(&[
                frame + i / 512.,
                frame / 32. + i / 2048.,
                frame / 4096.,
                -i / 65536.,
                0.001,
                0.125,
                frame / 128.,
                i / 512.,
            ]);
            for (j, e) in row[10..14].iter_mut().enumerate() {
                *e = (frame + (j + 1) as f32) / 64. + i / 2048.;
            }
            let columns = if heated { 17 } else { 8 };
            dump.extend(row[..columns].iter().flat_map(|v| v.to_le_bytes()));
        }
        fs::write(work.join(format!("dump{index:03}")), dump).unwrap();
    }
    FluidArgs {
        dfile: work.join("dump").to_str().unwrap().into(),
        hfile: work.join("header").to_str().unwrap().into(),
        gfile: work.join("grid").to_str().unwrap().into(),
        nt: 2,
        indf: 40,
        ..Default::default()
    }
}

#[test]
fn compact_dump_window_and_ray_samples_match_fortran() {
    let work = std::env::temp_dir().join(format!("grtrans-harmpi-window-{}", std::process::id()));
    fs::create_dir_all(&work).unwrap();
    let mut lines = include_str!("../../../reference/fixtures/fortran/harmpi_window.txt").lines();
    let mut maxima = [0f64; 3];
    let mut exact = 0;
    let mut count = 0;
    for heated in [false, true] {
        let args = write_dumps(&work, heated);
        let mut loaded = try_load_fluid_model("HARMPI", 0.5, &args).unwrap();
        for stage in 0..8 {
            let mut fields = lines.next().unwrap().split_whitespace();
            assert_eq!(fields.next(), Some("step"));
            assert_eq!(fields.next(), Some(if heated { "1" } else { "0" }));
            assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), stage);
            let newest = fields.next().unwrap().parse::<i32>().unwrap();
            let dt = fields.next().unwrap().parse::<f64>().unwrap();
            if stage > 0 {
                let ModelState::Harmpi(window) = &mut loaded.state else {
                    panic!("unexpected model")
                };
                let window = Arc::make_mut(window);
                if stage == 7 {
                    // Reload after an interrupted two-dump read, at the same observer time.
                    fs::rename(work.join("dump047"), work.join("held")).unwrap();
                    assert!(window.advance(dt).is_err());
                    fs::rename(work.join("held"), work.join("dump047")).unwrap();
                }
                window.advance(dt).unwrap();
            }
            let rows: Vec<Vec<f64>> = lines
                .by_ref()
                .take(6)
                .map(|line| {
                    line.split_whitespace()
                        .map(|v| v.parse().unwrap())
                        .collect()
                })
                .collect();
            assert_eq!(rows.len(), 6);
            let ray: Vec<_> = rows
                .iter()
                .map(|row| FourVector::flat(row[..4].try_into().unwrap()))
                .collect();
            let mut fluid = initialize_fluid_model(&loaded, ray.len());
            get_fluid_vars(&mut loaded, &ray, &[], 0.5, &mut fluid);
            assert_eq!(fluid.rho[0].floor() as i32, newest, "stage {stage}");
            assert_eq!(fluid.kela.is_empty(), !heated);
            assert!(fluid.kel_extra.iter().all(|v| v.is_empty() != heated));
            for (i, row) in rows.iter().enumerate() {
                // Rust represents absent electron entropy with empty arrays.
                let entropy = std::iter::once(&fluid.kela)
                    .chain(&fluid.kel_extra)
                    .filter_map(|field| field.get(i).copied());
                let fields = [fluid.rho[i], fluid.p[i], fluid.bmag[i]]
                    .into_iter()
                    .chain(entropy)
                    .map(f64::from)
                    .chain(fluid.u[i].data)
                    .chain(fluid.b[i].data)
                    .chain(fluid.u[i].metric.0);
                assert_eq!(row.len(), 29);
                assert_eq!(fluid.b[i].metric, fluid.u[i].metric);
                let columns = (0..25).filter(|j| heated || !(3..7).contains(j));
                for (j, got) in columns.zip(fields) {
                    let want = row[4 + j];
                    let group = usize::from(j >= 7) + usize::from(j >= 15);
                    let e = (got - want).abs() / want.abs().max(1.);
                    assert!(
                        e < 2e-6,
                        "stage {stage} ray {i} column {j}: {got} vs {want}"
                    );
                    maxima[group] = maxima[group].max(e);
                    exact += usize::from(got == want);
                    count += 1;
                }
            }
        }
    }
    assert!(lines.next().is_none());
    assert_eq!(count, 2208);
    fs::remove_dir_all(work).unwrap();
    eprintln!(
        "HARMPI window {exact}/{count} exact, scaled field, vector and metric errors {maxima:?}"
    );
}
