use grtrans::inputs::{read_inputs, Inputs};
use grtrans::run::{fluid_arguments, load_input_fluid};
use std::path::Path;

#[test]
fn model_arguments_from_a_deck_match_the_original_assignment() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference");
    let mut inputs = read_inputs(&root.join("upstream/fluid_arguments.in"));
    let full = fluid_arguments(&inputs).unwrap();
    assert!(full.dfile.len() > 100);
    inputs.apply_fortran_fluid_string_width();
    let a = fluid_arguments(&inputs).unwrap();
    let mut expected =
        include_str!("../../../reference/fixtures/fortran/fluid_arguments.txt").lines();
    for text in [&a.dfile, &a.hfile, &a.gfile, &a.sim] {
        assert_eq!(text, expected.next().unwrap());
    }
    let ints = [
        a.nt,
        a.indf,
        a.nfiles,
        a.jonfix,
        a.nw,
        a.nfreq_tab,
        a.nr,
        a.offset,
        a.dindf,
        a.magcrit,
        a.bl06,
    ];
    let original: Vec<i32> = expected
        .next()
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(ints.as_slice(), original);
    let values = [
        a.rspot, a.r0spot, a.n0spot, a.tscl, a.rscl, a.wmin, a.wmax, a.fmin, a.fmax, a.rmax,
        a.sigt, a.fcol, a.mdot, a.mbh, a.nscl, a.nnthscl, a.nnthp, a.beta, a.np, a.tp, a.rin,
        a.rout, a.thin, a.thout, a.phiin, a.phiout, a.scalefac, a.sigcut,
    ];
    let original: Vec<f64> = expected
        .next()
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(values.as_slice(), original);
    assert!(expected.next().is_none());
}

#[test]
fn snapshot_indices_outside_native_integer_range_fail_before_loading() {
    for index in [i64::from(i32::MIN) - 1, i64::from(i32::MAX) + 1] {
        let inputs = Inputs {
            findf: index,
            ..Default::default()
        };
        let err = load_input_fluid(&inputs).expect_err("out-of-range index accepted");
        assert!(err.contains(&format!("findf={index}")), "{err}");
    }
}

#[test]
fn legacy_model_initializers_use_their_declared_character_widths() {
    for (model, expected) in [
        ("NUMDISK", [40, 100, 100]),
        ("FFJET", [40, 100, 100]),
        ("HARM", [40, 40, 100]),
        ("HARM3D", [100, 100, 100]),
        ("THICKDISK", [100, 100, 40]),
        ("MB09", [100, 100, 20]),
    ] {
        let mut inputs = Inputs {
            fname: model.into(),
            fdfile: "d".repeat(110),
            fhfile: "h".repeat(110),
            fgfile: "g".repeat(110),
            fsim: "s".repeat(110),
            ..Default::default()
        };
        inputs.apply_fortran_fluid_string_width();
        assert_eq!(
            [inputs.fdfile.len(), inputs.fhfile.len(), inputs.fsim.len()],
            expected,
            "{model}"
        );
        assert_eq!(inputs.fgfile.len(), 100);
    }
}

#[test]
fn numdisk_camera_opens_the_first_forty_bytes_of_the_dump_name() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures/numdisk");
    let directory = std::env::temp_dir().join(format!("grtrans-fluid-args-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let prefix = "d".repeat(40);
    let deck = std::fs::read_to_string(root.join("inputs.in"))
        .unwrap()
        .replace("cflag=1,", "cflag=0,");
    std::fs::copy(root.join("phatdiskm8st25.bin"), directory.join(&prefix)).unwrap();
    std::fs::write(
        directory.join("files.in"),
        "&files ifile='inputs.in', ofile='camera.bin' /\n",
    )
    .unwrap();
    let render = |name: &str| {
        std::fs::write(
            directory.join("inputs.in"),
            deck.replace("phatdiskm8st25.bin", name),
        )
        .unwrap();
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_grtrans"))
            .current_dir(&directory)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        std::fs::read(directory.join("camera.bin")).unwrap()
    };
    let expected = render(&prefix);
    assert!(!expected.is_empty());
    assert_eq!(render(&format!("{prefix}.ignored")), expected);
    std::fs::remove_dir_all(directory).unwrap();
}
