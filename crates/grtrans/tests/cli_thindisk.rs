#![allow(clippy::chunks_exact_to_as_chunks)]
#![allow(clippy::needless_range_loop)]
#![allow(dead_code)]
//! End-to-end CLI test: run the `grtrans` binary on the THINDISK input deck
//! (binary output) and compare with the upstream reference fixture.

use std::io::Read;
use std::path::PathBuf;

fn read_record(f: &mut std::fs::File) -> Vec<u8> {
    let mut m = [0u8; 4];
    f.read_exact(&mut m).unwrap();
    let len = i32::from_le_bytes(m) as usize;
    let mut buf = vec![0u8; len];
    f.read_exact(&mut buf).unwrap();
    let mut m2 = [0u8; 4];
    f.read_exact(&mut m2).unwrap();
    assert_eq!(i32::from_le_bytes(m2) as usize, len);
    buf
}

#[test]
fn cli_thindisk_binary_output_matches_reference() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let fixture_dir = root.join("reference/fixtures/thindisk");
    let work = root.join("target/cli_thindisk_test");
    let _ = std::fs::remove_dir_all(&work);
    std::fs::create_dir_all(&work).unwrap();

    // patch cflag to 0 (binary output) for this test
    let inputs = std::fs::read_to_string(fixture_dir.join("inputs.in")).unwrap();
    let inputs = inputs.replace("cflag=1,", "cflag=0,");
    std::fs::write(work.join("inputs.in"), inputs).unwrap();
    std::fs::write(
        work.join("files.in"),
        "&files\n ifile=\"inputs.in\",\n ofile=\"grtrans_test.bin\",\n/\n",
    )
    .unwrap();

    let status = std::process::Command::new(env!("CARGO_BIN_EXE_grtrans"))
        .arg(work.join("files.in"))
        .current_dir(&work)
        .status()
        .unwrap();
    assert!(status.success(), "grtrans CLI failed");

    // parse the binary output: 25 images of 10000x4
    let mut f = std::fs::File::open(work.join("grtrans_test.bin")).unwrap();
    let reference: Vec<f64> = std::fs::read(fixture_dir.join("ivals.f64.bin"))
        .unwrap()
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let reference_freqs: Vec<_> = std::fs::read(fixture_dir.join("nu.f64.bin"))
        .unwrap()
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()) as f32)
        .collect();
    let npix = 10000usize;
    let nvals = 4usize;
    let nfreq = 25usize;
    let mut ours = vec![0.0f64; npix * nvals * nfreq];
    let mut seen = 0usize;
    while seen < nfreq {
        let hdr = read_record(&mut f);
        let dims: Vec<i32> = hdr
            .chunks_exact(4)
            .map(|c| i32::from_le_bytes(c.try_into().unwrap()))
            .collect();
        assert_eq!(dims, vec![100, 100, 4]);
        let nkey_rec = read_record(&mut f);
        let nkey = i32::from_le_bytes(nkey_rec[..4].try_into().unwrap());
        assert_eq!(nkey, 3);
        for expected in [100.0, 100.0, reference_freqs[seen]] {
            let value = f32::from_le_bytes(read_record(&mut f).try_into().unwrap());
            assert!(
                (value - expected).abs() <= 1e-6 * expected,
                "camera {seen}: {value} vs {expected}"
            );
        }
        let ab = read_record(&mut f);
        assert_eq!(ab.len(), 2 * npix * 4);
        let iv = read_record(&mut f);
        assert_eq!(iv.len(), npix * nvals * 4);
        let vals: Vec<f32> = iv
            .chunks_exact(4)
            .map(|c| f32::from_le_bytes(c.try_into().unwrap()))
            .collect();
        for i in 0..npix {
            for q in 0..nvals {
                ours[(i * nvals + q) * nfreq + seen] = vals[i * nvals + q] as f64;
            }
        }
        seen += 1;
    }
    let num: f64 = ours
        .iter()
        .zip(reference.iter())
        .map(|(a, b)| (a - b).abs())
        .sum();
    let den: f64 = reference.iter().map(|b| b.abs()).sum();
    let err = num / den;
    println!("CLI THINDISK relative error vs reference: {err:e}");
    assert!(err < 1e-2, "CLI THINDISK error {err:e}");
}

#[test]
fn face_on_disk_has_local_polarization_but_cancels_across_the_image() {
    let deck = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../reference/fixtures/thindisk/inputs.in");
    let mut inputs = grtrans::inputs::read_inputs(&deck);
    inputs.nfreq = 1;
    inputs.mumin = 1.0;
    inputs.mumax = 1.0;
    let images = grtrans::run::run(&inputs);
    assert_eq!(images.len(), 1);
    let mut intensity = 0.0;
    let mut q_sum = 0.0;
    let mut u_sum = 0.0;
    let mut polarized_intensity = 0.0;
    for pixel in images[0].ivals.chunks_exact(4) {
        let q = f64::from(pixel[1]);
        let u = f64::from(pixel[2]);
        intensity += f64::from(pixel[0]);
        q_sum += q;
        u_sum += u;
        polarized_intensity += q.hypot(u);
    }
    assert!(intensity > 0.0);
    assert!(polarized_intensity / intensity > 1e-3);
    assert!(q_sum.hypot(u_sum) / intensity < 1e-7);
}

#[test]
fn unsupported_fluid_model_exits_before_replacing_output() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let work = root
        .join("target")
        .join(format!("unsupported_fluid_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    let fixture = root.join("reference/fixtures/thindisk");
    std::fs::copy(fixture.join("files.in"), work.join("files.in")).unwrap();
    let template = std::fs::read_to_string(fixture.join("inputs.in")).unwrap();
    std::fs::write(
        work.join("inputs.in"),
        template.replace("'THINDISK'", "'BOX'"),
    )
    .unwrap();
    let output = work.join("grtrans.out");
    std::fs::write(&output, b"previous result").unwrap();
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_grtrans"))
        .current_dir(&work)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("unsupported fluid model fname=\"BOX\"")
    );
    assert_eq!(std::fs::read(output).unwrap(), b"previous result");
    std::fs::remove_dir_all(work).unwrap();
}
