//! Run with reference/upstream/grmhd_window.py, which supplies the generated simulation files.
use grtrans_core::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, try_load_fluid_model, FluidArgs,
};
use std::{env, fs, path::PathBuf};

fn fields(line: &str) -> Vec<f64> {
    line.split_whitespace()
        .map(|word| word.parse().unwrap())
        .collect()
}

#[test]
#[ignore = "run reference/upstream/grmhd_window.py to generate the input snapshots"]
fn fluid_samples_match_fortran() {
    let dir = PathBuf::from(env::var_os("GRTRANS_WINDOW_DUMPS").unwrap());
    let model = env::var("GRTRANS_WINDOW_MODEL").unwrap();
    let args = FluidArgs {
        dfile: dir.join("dump").display().to_string(),
        hfile: dir.join("header").display().to_string(),
        gfile: dir
            .join(env::var("GRTRANS_WINDOW_GRID").unwrap())
            .display()
            .to_string(),
        nt: 2,
        indf: 40,
        ..Default::default()
    };
    let reference = fs::read_to_string(env::var_os("GRTRANS_WINDOW_FIXTURE").unwrap()).unwrap();
    let mut lines = reference.lines();
    let mut flow = try_load_fluid_model(&model, 0.9375, &args).unwrap();
    let mut fluid = initialize_fluid_model(&flow, 8);
    let mut worst = 0_f64;
    let mut fluid_worst = 0_f64;
    let mut count = 0;
    for (stage, index) in [40, 40, 41, 43, 46].into_iter().enumerate() {
        let clock = fields(lines.next().unwrap());
        assert_eq!(clock[..2], [stage as f64, f64::from(index)]);
        if stage > 0 {
            flow.advance(clock[2]).unwrap();
        }
        let rows: Vec<_> = lines.by_ref().take(8).map(fields).collect();
        assert_eq!(rows.len(), 8);
        let ray: Vec<_> = rows
            .iter()
            .map(|row| FourVector::flat(row[..4].try_into().unwrap()))
            .collect();
        get_fluid_vars(&mut flow, &ray, &[], 0.9375, &mut fluid);
        for (i, row) in rows.iter().enumerate() {
            let mut values: Vec<_> = [fluid.rho[i], fluid.p[i], fluid.bmag[i]]
                .into_iter()
                .map(f64::from)
                .chain(fluid.u[i].data)
                .chain(fluid.b[i].data)
                .chain(fluid.u[i].metric.0)
                .collect();
            assert_eq!(fluid.u[i].metric, fluid.b[i].metric);
            if model == "IHARM" {
                values.push(fluid.gamma.into());
                if !fluid.kela.is_empty() {
                    values.push(fluid.kela[i].into());
                }
            }
            assert_eq!(row.len(), 4 + values.len());
            for (j, (got, want)) in values.into_iter().zip(&row[4..]).enumerate() {
                let error = (got - want).abs() / want.abs().max(1.);
                assert!(error < 2e-5,"{model} stage {stage} point {i} field {j}: {got} vs {want}, scaled error {error:e}");
                if !(11..21).contains(&j) {
                    fluid_worst = fluid_worst.max(error);
                }
                worst = worst.max(error);
                count += 1;
            }
        }
    }
    assert!(lines.next().is_none());
    eprintln!(
        "{model}: {count} values, maximum scaled error {worst:e}, fluid fields {fluid_worst:e}"
    );
}
