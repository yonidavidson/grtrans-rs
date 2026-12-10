use grtrans::inputs::{parse_namelists, read_files_in, read_inputs, Nml};
use std::path::Path;

#[test]
fn reads_the_same_fields_as_the_original_grtrans_module() {
    let reference = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference");
    assert_eq!(
        read_files_in(&reference.join("upstream/namelist_files.in")),
        ("inputs.in".into(), "native.fits".into())
    );
    let deck = read_inputs(&reference.join("upstream/namelist_inputs.in"));
    let original = read_inputs(&reference.join("fixtures/fortran/namelist_canonical.txt"));
    assert_eq!(deck, original);
    assert_eq!(deck.nn, [3, 4, 1]);
    assert_eq!(deck.gridvals, [-21., 21., -15., 15.]);
    assert_eq!(deck.coefindx, [1, 0, 1, 0, 1, 1, 1]);
    assert_eq!(deck.fdfile, "path/one 'quoted' file, a=b!");
    let fixture =
        std::fs::read_to_string(reference.join("fixtures/fortran/namelist_thindisk.txt")).unwrap();
    let pixels: Vec<f64> = fixture
        .split_whitespace()
        .map(|x| x.parse().unwrap())
        .collect();
    let images = grtrans::run::run(&deck);
    assert_eq!(images.len(), 2);
    assert_eq!(pixels.len(), 2 * 12 * 4);
    for (image, expected) in images.iter().zip(pixels.as_chunks::<48>().0) {
        assert_eq!((image.nx, image.ny, image.nvals), (3, 4, 4));
        let mut diff = [0.; 4];
        let mut scale = [0.; 4];
        for (i, (&x, &y)) in image.ivals.iter().zip(expected).enumerate() {
            diff[i % 4] += (f64::from(x) - y).abs();
            scale[i % 4] += y.abs();
        }
        for (error, reference) in diff.into_iter().zip(scale) {
            assert!(
                error <= 1e-6 * reference,
                "{error} exceeds tolerance at {reference}"
            );
        }
    }
}

#[test]
fn null_values_retain_defaults_and_previous_assignments() {
    let groups = parse_namelists("&GEODATA NN=,4, NN(3)=2  gridvals(4:1:-2)=2*3 /");
    let n = Nml::new(&groups["geodata"]);
    assert_eq!(n.i64_array("nn", [5, 6, 7]), [5, 4, 2]);
    assert_eq!(n.f64_array("gridvals", [1.; 4]), [1., 3., 1., 3.]);
}

#[test]
fn substring_preserves_initial_text_and_truncates_to_declared_width() {
    let groups = parse_namelists("&fluiddata fname(5:7)='X' / &files ifile(200:)='End' /");
    assert_eq!(
        Nml::new(&groups["fluiddata"]).string("fname", ""),
        "THINX  K"
    );
    let path = Nml::new(&groups["files"]).string("ifile", "");
    assert_eq!(path.len(), 200);
    assert!(path.starts_with("inputs.in"));
    assert!(path.ends_with('E'));
}

#[test]
fn native_namelist_grids_and_visible_weights() {
    use grtrans::inputs::{emissivity_arguments, freqs, mdots, mus};
    let reference = include_str!("../../../reference/fixtures/fortran/namelist_grids.txt");
    let mut lines = reference.lines();
    let path = std::env::temp_dir().join(format!("grtrans-input-grids-{}.in", std::process::id()));
    for weights in 0..=6 {
        let header: Vec<i64> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let [count, nf, nm, ni, nx, ny, steps] = header[..] else {
            panic!("invalid grid fixture")
        };
        assert_eq!(count, weights);
        std::fs::write(&path, format!("&geodata nmu={ni}, mumin=.9, mumax=-.7, nn=3,5,9, gridvals=-1,2,-3,4 /\n&fluiddata nmdot={nm}, mdotmin=381.25, mdotmax=1.125 /\n&emisdata nfreq={nf}, fmin=2.125, fmax=9.77e19, delta=2.25, nweights={weights} /\n&general /\n&harm /\n&analytic /\n")).unwrap();
        let deck = read_inputs(&path);
        assert_eq!(deck.nn, [nx, ny, steps]);
        let values = deck
            .gridvals
            .into_iter()
            .chain(freqs(&deck))
            .chain(mdots(&deck))
            .chain(mus(&deck))
            .collect::<Vec<_>>();
        let numbers = |line: &str| {
            line.split_whitespace()
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let expected = numbers(lines.next().unwrap());
        assert_eq!(values.len(), expected.len());
        for (actual, reference) in values.into_iter().zip(expected) {
            assert!(
                (actual - reference).abs() <= 2e-14 * reference.abs().max(1.0),
                "{actual} vs {reference}"
            );
        }
        assert_eq!(
            emissivity_arguments(&deck).unwrap(),
            numbers(lines.next().unwrap())
        );
    }
    assert!(lines.next().is_none());
    std::fs::remove_file(path).unwrap();
}

#[test]
fn camera_respects_the_requested_number_of_maxwellian_weights() {
    let template = read_inputs(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/upstream/powerlaw_heating.in"),
    );
    let data = include_str!("../../../reference/fixtures/fortran/maxwellian_cameras.txt");
    let mut cases = 0;
    for block in data.split("# ").skip(1) {
        let (header, pixels) = block.split_once('\n').unwrap();
        let (name, count) = header.split_once(' ').unwrap();
        let mut deck = template.clone();
        deck.ename = name.to_owned();
        deck.nweights = count.parse().unwrap();
        deck.delta = 2.0;
        let images = grtrans::run::try_run(&deck).unwrap();
        assert_eq!(images.len(), 1);
        let camera = &images[0];
        assert_eq!((camera.nx, camera.ny, camera.nvals), (4, 4, 4));
        let reference: Vec<f64> = pixels
            .split_whitespace()
            .map(|v| v.parse().unwrap())
            .collect();
        assert_eq!(camera.ivals.len(), 64);
        assert_eq!(reference.len(), 64);
        for component in 0..4 {
            let mut error = 0.0;
            let mut scale = 0.0;
            for i in (component..64).step_by(4) {
                error += (f64::from(camera.ivals[i]) - reference[i]).abs();
                scale += reference[i].abs();
            }
            let relative = error / scale;
            println!("{name} {count} Stokes {component} {relative:e}");
            assert!(
                relative < 2e-5,
                "{header}, component {component}, relative L1 error {relative:e}"
            );
        }
        cases += 1;
    }
    assert_eq!(cases, 6);
}

#[test]
fn explicit_emissivity_arguments_override_the_namelist_defaults() {
    use grtrans::inputs::{emissivity_arguments, Inputs};
    let mut inputs = Inputs {
        ename: "MAXJUTT".to_string(),
        nweights: 7,
        ..Default::default()
    };
    assert!(emissivity_arguments(&inputs).is_err());
    inputs.epotherargs = Some(vec![2.7, 0.2, 1.3]);
    assert_eq!(emissivity_arguments(&inputs).unwrap(), [2.7, 0.2, 1.3]);
}
