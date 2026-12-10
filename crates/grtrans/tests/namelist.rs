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
