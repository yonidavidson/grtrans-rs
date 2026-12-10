#![cfg(feature = "cfitsio")]
use grtrans_io::fits::{FitsFile, ImageHeader, Keyword};
use std::path::{Path, PathBuf};
fn reference() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures/fortran/fits_images.fits")
}
fn primary() -> ImageHeader {
    ImageHeader {
        simple: true,
        bitpix: 32,
        axes: vec![3, 2],
        parameter_count: 0,
        group_count: 1,
        extend: true,
    }
}

fn check_pixels(path: &Path) {
    let mut f = FitsFile::open(path, false).unwrap();
    assert_eq!(f.header().unwrap(), primary());
    let mut ints = [0; 3];
    assert!(f.read_i32(1, 2, -123, &mut ints).unwrap());
    assert_eq!(ints, [-2, -123, 101]);
    f.select_hdu(2).unwrap();
    let header = f.header().unwrap();
    assert_eq!((header.bitpix, header.axes), (-32, vec![3, 2]));
    let mut single = [0.; 6];
    assert!(f.read_f32(1, 1, -100., &mut single).unwrap());
    assert_eq!(single, [0.125, -2.5, 4.25, 10., -100., 30.]);
    f.select_hdu(3).unwrap();
    let header = f.header().unwrap();
    assert_eq!((header.bitpix, header.axes), (-64, vec![3, 2]));
    let mut double = [0.; 6];
    assert!(!f.read_f64(1, 1, -999., &mut double).unwrap());
    assert_eq!(double, [1. / 7., 2. / 7., 3. / 7., 4. / 7., 5. / 7., 0.75]);
    assert!(f.select_hdu(4).is_err());
    f.close().unwrap();
}

#[test]
fn reads_and_reproduces_fortran_image_hdus() {
    check_pixels(&reference());
    let path =
        std::env::temp_dir().join(format!("grtrans-fits-images-{}.fits", std::process::id()));
    let mut f = FitsFile::create(&path).unwrap();
    f.write_header(&primary()).unwrap();
    f.write_keyword("BLANK", Keyword::Integer(-999), "reference")
        .unwrap();
    f.write_i32(1, 1, &[11, -2, -999, 14, 15, 16]).unwrap();
    f.write_i32(1, 4, &[101, 102]).unwrap();
    f.new_extension().unwrap();
    f.write_image_header(-32, &[3, 2]).unwrap();
    f.write_keyword("WEIGHT", Keyword::Float(0.125, 4), "reference")
        .unwrap();
    f.write_f32(1, 1, &[0.125, -2.5, 4.25, 10., 20., 30.])
        .unwrap();
    f.write_f32(1, 5, &[f32::NAN]).unwrap();
    f.new_extension().unwrap();
    f.write_image_header(-64, &[3, 2]).unwrap();
    f.write_keyword("FREQ", Keyword::Double(230e9, 8), "reference")
        .unwrap();
    f.write_keyword("MODEL", Keyword::Text("Dexter's test"), "reference")
        .unwrap();
    f.write_f64(
        1,
        1,
        &[1. / 7., 2. / 7., 3. / 7., 4. / 7., 5. / 7., 6. / 7.],
    )
    .unwrap();
    f.write_f64(1, 6, &[0.75]).unwrap();
    f.close().unwrap();
    check_pixels(&path);
    // Ignore CFITSIO's default explanatory comments, which can change by version.
    let actual = std::fs::read(&path).unwrap();
    let native = std::fs::read(reference()).unwrap();
    assert_eq!(actual.len(), native.len());
    for (a, b) in actual
        .as_chunks::<5760>()
        .0
        .iter()
        .zip(native.as_chunks::<5760>().0)
    {
        assert_eq!(&a[2880..], &b[2880..]);
        for key in ["BLANK   ", "WEIGHT  ", "FREQ    ", "MODEL   "] {
            let card = |h: &[u8]| {
                h[..2880]
                    .as_chunks::<80>()
                    .0
                    .iter()
                    .find(|c| c.starts_with(key.as_bytes()))
                    .map(|c| c.to_vec())
            };
            assert_eq!(card(a), card(b));
        }
    }
    FitsFile::open(&path, true).unwrap().delete().unwrap();
    assert!(!path.exists());
}

#[test]
fn compares_both_fortran_read_ranks_and_keyword_wrappers() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/fits_readback.txt").lines();
    let mut file = FitsFile::open(reference(), false).unwrap();
    for rank in 1..=2 {
        for (hdu, bitpix) in [(1, 32), (2, -32), (3, -64)] {
            file.select_hdu(hdu).unwrap();
            let row: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(row.len(), 10);
            assert_eq!(row[..3], [bitpix as f64, rank as f64, 0.]);
            // A rank-two Fortran image has the same pixel order as a flat Rust slice.
            let (any_null, pixels) = match bitpix {
                32 => {
                    let mut pixels = [0; 6];
                    let null = file.read_i32(1, 1, -123, &mut pixels).unwrap();
                    (null, pixels.map(f64::from))
                }
                -32 => {
                    let mut pixels = [0.; 6];
                    let null = file.read_f32(1, 1, -100., &mut pixels).unwrap();
                    (null, pixels.map(f64::from))
                }
                -64 => {
                    let mut pixels = [0.; 6];
                    let null = file.read_f64(1, 1, -999., &mut pixels).unwrap();
                    (null, pixels)
                }
                _ => unreachable!(),
            };
            assert_eq!(any_null, row[3] != 0.);
            assert_eq!(pixels, row[4..]);
        }
    }
    file.close().unwrap();

    let path = std::env::temp_dir().join(format!("grtrans-fits-keys-{}.fits", std::process::id()));
    let mut scratch = FitsFile::create(&path).unwrap();
    scratch
        .write_header(&ImageHeader {
            simple: true,
            bitpix: 8,
            axes: vec![1],
            parameter_count: 0,
            group_count: 1,
            extend: true,
        })
        .unwrap();
    scratch
        .write_keyword("COUNT", Keyword::Integer(37), "readback")
        .unwrap();
    scratch
        .write_keyword("SCALE", Keyword::Double(1.25, 4), "readback")
        .unwrap();
    scratch.close().unwrap();
    let bytes = std::fs::read(&path).unwrap();
    for _ in 0..2 {
        let expected = lines.next().unwrap().as_bytes();
        assert!(bytes[..2880]
            .chunks_exact(80)
            .any(|card| card.starts_with(expected)
                && card[expected.len()..].iter().all(|&c| c == b' ')));
    }
    FitsFile::open(&path, true).unwrap().delete().unwrap();
    assert!(!path.exists());
    assert_eq!(lines.next(), Some("0 0")); // Native delete status and remaining file flag.
    assert_eq!(lines.next(), None);
}
