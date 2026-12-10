use std::{fs, path::Path, process::Command};

fn rows(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .map(|line| {
            line.split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect()
        })
        .collect()
}

#[test]
fn final_pixel_dump_matches_the_fortran_reader_layout() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures");
    let dir = std::env::temp_dir().join(format!("grtrans-geodebug-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let dump = dir.join("geodebug.out");
    let _ = fs::remove_file(&dump);
    fs::write(
        dir.join("files.in"),
        "&files\n ifile='inputs.in',ofile='camera.bin',\n/\n",
    )
    .unwrap();
    let deck = fs::read_to_string(fixtures.join("sariaf/inputs.in"))
        .unwrap()
        .replace("nn=100,100,400", "nn=3,3,35")
        .replace("i2=10000", "i2=3")
        .replace("iname='lsoda'", "iname='delo'")
        .replace("nvals=1", "nvals=4");
    let run = |deck: &str| {
        fs::write(dir.join("inputs.in"), deck).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_grtrans"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "2")
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    };
    run(&deck);
    assert!(!dump.exists());
    let image = fs::read(dir.join("camera.bin")).unwrap();
    let deck = deck.replace("debug=0", "debug=1");
    run(&deck);
    assert_eq!(fs::read(dir.join("camera.bin")).unwrap(), image);
    let actual = rows(&fs::read_to_string(&dump).unwrap());
    let reference = rows(include_str!(
        "../../../reference/fixtures/fortran/geodebug_sariaf_delo.txt"
    ));
    assert_eq!(actual.len(), 64);
    assert_eq!(actual[0][8], actual[63][0]); // calculated normalization in both positions
    for (i, (result, reference)) in actual.iter().zip(reference).enumerate() {
        assert_eq!(result.len(), reference.len(), "row {i}");
        if i == 0 {
            for j in [0, 1, 2, 3, 4, 5, 6, 7, 9, 10] {
                assert_eq!(result[j], reference[j]);
            }
            continue;
        }
        let difference = result
            .iter()
            .zip(&reference)
            .map(|(x, y)| (x - y).abs())
            .sum::<f64>();
        let scale = reference.iter().map(|v| v.abs()).sum::<f64>();
        if i == 59 {
            // Temporal projection of B is zero for an exactly orthogonal field.
            assert!(result
                .iter()
                .zip(reference)
                .all(|(x, y)| (x - y).abs() < 2e-6));
        } else {
            assert!(
                difference <= 3e-6 * scale,
                "row {i}, absolute difference {difference}, scale {scale}"
            );
        }
    }
    run(&deck.replace("i1=1", "i1=3"));
    assert_eq!(rows(&fs::read_to_string(&dump).unwrap()), actual);
    fs::remove_dir_all(dir).unwrap();
}
