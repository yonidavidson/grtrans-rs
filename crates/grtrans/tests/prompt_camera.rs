use std::{
    fs,
    io::Write,
    process::{Command, Stdio},
};

#[test]
fn prompted_camera_matches_an_explicit_deck() {
    let dir = std::env::temp_dir().join(format!("grtrans-prompt-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(
        dir.join("files.in"),
        "&files ifile='inputs.in', ofile='image.bin' /",
    )
    .unwrap();
    let deck="&geodata standard=1, nn=3,3,24, gridvals=-9,9,-8,8, spin=.9375, mumin=.5, mumax=.5, nmu=1 /\n&fluiddata fname='SARIAF' /\n&general cflag=0, nvals=4 /\n&emisdata ename='POLSYNCHTH' /";
    fs::write(dir.join("inputs.in"), deck).unwrap();
    let command = || {
        let mut c = Command::new(env!("CARGO_BIN_EXE_grtrans"));
        c.current_dir(&dir);
        c
    };
    assert!(command().output().unwrap().status.success());
    let expected = fs::read(dir.join("image.bin")).unwrap();
    assert!(!expected.is_empty());
    fs::remove_file(dir.join("image.bin")).unwrap();
    fs::write(
        dir.join("inputs.in"),
        deck.replace("standard=1", "standard=99")
            .replace("nn=3,3,24", "nn=1,1,1"),
    )
    .unwrap();
    let mut child = command()
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b".9375\n.5\n2\n-9 9 -8 8\n3 3\n24\n0\n1\n")
        .unwrap();
    assert!(child.wait_with_output().unwrap().status.success());
    assert_eq!(fs::read(dir.join("image.bin")).unwrap(), expected);
    fs::remove_dir_all(dir).unwrap();
}
