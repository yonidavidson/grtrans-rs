use grtrans::inputs::{load_model_from_file, parse_namelists, read_model_inputs, Nml};
use grtrans_physics::fluid::{FluidArgs, ModelState};
use grtrans_physics::models::phatdisk::phatdisk_vals;
use std::path::{Path, PathBuf};

fn deck(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../reference/upstream/model_inputs")
        .join(name)
}

#[test]
fn matches_readback_from_every_standalone_fortran_reader() {
    let mut readers = 0;
    for case in include_str!("../../../reference/fixtures/fortran/model_inputs.txt")
        .split('@')
        .skip(1)
    {
        let (model, native) = case.split_once('\n').unwrap();
        let input = match model {
            "HARM3D" | "HARMPI" | "IHARM" | "HOTSPOT" => "extended.in",
            _ => "models.in",
        };
        let args = read_model_inputs(model, Some(&deck(input)), FluidArgs::default()).unwrap();
        let groups = parse_namelists(native);
        let block = groups.values().next().unwrap();
        let n = Nml::new(block);
        for key in block.keys() {
            match key.as_str() {
                "dfile" => assert_eq!(args.dfile, n.string(key, "")),
                "gfile" => assert_eq!(args.gfile, n.string(key, "")),
                "hfile" => assert_eq!(args.hfile, n.string(key, "")),
                "sim" => assert_eq!(args.sim, n.string(key, "")),
                "nt" => assert_eq!(i64::from(args.nt), n.i64(key, 0)),
                "indf" => assert_eq!(i64::from(args.indf), n.i64(key, 0)),
                "nfiles" => assert_eq!(i64::from(args.nfiles), n.i64(key, 0)),
                "jonfix" => assert_eq!(i64::from(args.jonfix), n.i64(key, 0)),
                "offset" => assert_eq!(i64::from(args.offset), n.i64(key, 0)),
                "dindf" => assert_eq!(i64::from(args.dindf), n.i64(key, 0)),
                "magcrit" => assert_eq!(i64::from(args.magcrit), n.i64(key, 0)),
                "bl06" => assert_eq!(i64::from(args.bl06), n.i64(key, 0)),
                "nw" => assert_eq!(i64::from(args.nw), n.i64(key, 0)),
                "nr" => assert_eq!(i64::from(args.nr), n.i64(key, 0)),
                "nfreq_tab" => assert_eq!(i64::from(args.nfreq_tab), n.i64(key, 0)),
                "rspot" => assert_eq!(args.rspot, f64::from(n.f64(key, 0.) as f32)),
                "r0spot" => assert_eq!(args.r0spot, f64::from(n.f64(key, 0.) as f32)),
                "n0spot" => assert_eq!(args.n0spot, f64::from(n.f64(key, 0.) as f32)),
                "tscl" => assert_eq!(args.tscl, f64::from(n.f64(key, 0.) as f32)),
                "rscl" => assert_eq!(args.rscl, f64::from(n.f64(key, 0.) as f32)),
                "mbh" => assert_eq!(args.mbh, f64::from(n.f64(key, 0.) as f32)),
                "mdot" => assert_eq!(args.mdot, f64::from(n.f64(key, 0.) as f32)),
                "rmax" => assert_eq!(args.rmax, f64::from(n.f64(key, 0.) as f32)),
                "wmin" => assert_eq!(args.wmin, f64::from(n.f64(key, 0.) as f32)),
                "wmax" => assert_eq!(args.wmax, f64::from(n.f64(key, 0.) as f32)),
                "fmin" => assert_eq!(args.fmin, f64::from(n.f64(key, 0.) as f32)),
                "fmax" => assert_eq!(args.fmax, f64::from(n.f64(key, 0.) as f32)),
                "sigt" => assert_eq!(args.sigt, f64::from(n.f64(key, 0.) as f32)),
                "fcol" => assert_eq!(args.fcol, f64::from(n.f64(key, 0.) as f32)),
                _ => panic!("undocumented native field {model}.{key}"),
            }
        }
        readers += 1;
    }
    assert_eq!(readers, 14);
}

#[test]
fn initializes_disk_from_both_groups_and_reproduces_native_spectrum() {
    let loaded = load_model_from_file(
        "PHATDISK",
        0.5,
        Some(&deck("models.in")),
        FluidArgs::default(),
    )
    .unwrap();
    let ModelState::Phatdisk(state) = loaded.state else {
        panic!("expected a disk");
    };
    let counts = (state.nw, state.nr, state.nfreq_tab);
    assert_eq!(counts, (23, 18, 4));
    let mut worst_flux: f64 = 0.;
    let mut worst_omega: f64 = 0.;
    for row in include_str!("../../../reference/fixtures/fortran/model_phatdisk.txt").lines() {
        let native: Vec<f64> = row.split_whitespace().map(|v| v.parse().unwrap()).collect();
        let (flux, omega) = phatdisk_vals(&state, &[native[0] as f32], 0.5);
        let error = (f64::from(omega[0]) / native[1] - 1.).abs();
        worst_omega = worst_omega.max(error);
        for (v, f) in flux.iter().zip(&native[2..]) {
            if *f == 0. {
                assert_eq!(*v, 0.);
            } else {
                let err = (f64::from(*v) / f - 1.).abs();
                assert!(err.is_finite());
                worst_flux = worst_flux.max(err);
            }
        }
    }
    assert!(worst_flux < 2e-5, "relative flux error {worst_flux:e}");
    assert!(
        worst_omega < 2e-6,
        "relative angular velocity error {worst_omega:e}"
    );
}

#[test]
fn rejects_another_models_fields_and_preserves_omitted_settings() {
    let bad =
        read_model_inputs("HARM", Some(&deck("extended.in")), FluidArgs::default()).unwrap_err();
    assert!(bad.contains("gfile"));
    let base = FluidArgs {
        rin: 3.5,
        rout: 120.,
        ..FluidArgs::default()
    };
    let args = read_model_inputs("THINDISK", Some(&deck("models.in")), base).unwrap();
    assert_eq!((args.rin, args.rout), (3.5, 120.));
    assert!(read_model_inputs("TOY", None, FluidArgs::default()).is_err());
}
