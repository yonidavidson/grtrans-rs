use grtrans::camera::{kwrite_raytrace_camera, write_raytrace_camera, CameraFormat, CameraKeyword};
use grtrans::run::Image;

#[test]
fn standalone_frames_match_the_two_native_formats() {
    let mut binary = Vec::new();
    let mut fits = Vec::new();
    let mut keyed_binary = Vec::new();
    let mut keyed_fits = Vec::new();
    for frame in 1..=3 {
        let (nx, ny) = (4 - frame, frame + 1);
        let stokes = if frame == 2 { 1 } else { 4 };
        let mut image = Image::camera(nx, ny, stokes, frame % 2, 0.).unwrap();
        assert!(image.ivals.iter().all(|&v| v == 0.));
        assert_eq!(image.ab.len(), nx * ny);
        for pixel in (0..nx * ny).rev() {
            let one = pixel + 1;
            let pos = [one as f32 / 8. + frame as f32, -(one as f32) / 4.];
            let values: Vec<f32> = (1..=image.nvals)
                .map(|channel| (frame * 100 + one * 10 + channel) as f32 / 4.)
                .collect();
            image.save_pixel(pixel, pos, &values).unwrap();
        }
        let values = vec![-(frame as f32); image.nvals];
        image
            .save_pixel(1, [-(frame as f32), 0.125], &values)
            .unwrap();
        let keys = [
            CameraKeyword {
                name: "FREQ",
                value: frame as f32 * 230e9,
                comment: "observing frequency",
            },
            CameraKeyword {
                name: "EXPOSURE",
                value: if frame == 3 {
                    -0.0
                } else {
                    0.125 * frame as f32
                },
                comment: "exposure seconds",
            },
            CameraKeyword {
                name: "view angle",
                value: -0.078125,
                comment: "inclination",
            },
        ];
        let keys = &keys[..[0, 1, 3][frame - 1]];
        write_raytrace_camera(&mut binary, &image, CameraFormat::Binary, frame == 1, keys).unwrap();
        write_raytrace_camera(&mut fits, &image, CameraFormat::Fits, frame == 1, keys).unwrap();
        let mut inputs = grtrans::inputs::Inputs {
            cflag: 0,
            standard: 1,
            mumin: -0.5,
            mumax: 0.75,
            nmu: 2,
            phi0: -0.25,
            spin: 0.875,
            uout: 0.01,
            uin: 0.5,
            rcut: 80.,
            nrotype: 2,
            gridvals: [-8., 8., -9., 9.],
            nn: [nx as i64, ny as i64, 30],
            fname: "THINDISK".into(),
            dt: 0.125,
            nt: 3,
            nload: 2,
            nmdot: 1,
            mdotmin: 3e13,
            mdotmax: 6e13,
            ename: "BBPOL".into(),
            mbh: 4e6,
            nfreq: 3,
            fmin: 1e8,
            fmax: 2e12,
            muval: 0.25,
            gmin: 1.,
            gmax: 100.,
            p1: 2.,
            p2: 3.,
            jetalpha: 0.1,
            stype: "const".into(),
            use_geokerr: frame != 2,
            nvals: stokes as i64,
            iname: "delo".into(),
            extra: (frame % 2) as i32,
            ..Default::default()
        };
        kwrite_raytrace_camera(&mut keyed_binary, &image, frame == 1, keys, &inputs).unwrap();
        inputs.cflag = 1;
        kwrite_raytrace_camera(&mut keyed_fits, &image, frame == 1, keys, &inputs).unwrap();
        image.release_pixels();
        assert_eq!((image.ab.capacity(), image.ivals.capacity()), (0, 0));
        assert_eq!(
            (image.nx, image.ny, image.nvals),
            (nx, ny, stokes + frame % 2)
        );
    }
    assert_eq!(
        binary.as_slice(),
        include_bytes!("../../../reference/fixtures/fortran/standalone_camera.dat")
    );
    assert_eq!(binary, keyed_binary);
    compare_fits(
        &fits,
        include_bytes!("../../../reference/fixtures/fortran/standalone_camera.fits"),
    );
    compare_fits(
        &keyed_fits,
        include_bytes!("../../../reference/fixtures/fortran/keyword_camera.fits"),
    );
}

fn compare_fits(fits: &[u8], expected: &[u8]) {
    assert_eq!(fits.len(), expected.len());
    // Compare each card separately to show its location if CFITSIO layout changes.
    for (offset, (a, b)) in fits
        .as_chunks::<80>()
        .0
        .iter()
        .zip(expected.as_chunks::<80>().0.iter())
        .enumerate()
    {
        assert_eq!(
            a,
            b,
            "offset {}: actual {:?}, expected {:?}",
            offset * 80,
            String::from_utf8_lossy(a),
            String::from_utf8_lossy(b)
        );
    }
}

#[test]
fn invalid_camera_storage_is_rejected_before_writing() {
    assert!(Image::camera(usize::MAX, 2, 1, 0, 0.).is_err());
    assert!(Image::camera(1, 1, usize::MAX, 1, 0.).is_err());
    let mut img = Image::camera(2, 1, 1, 1, 0.).unwrap();
    assert!(img.save_pixel(0, [1., 2.], &[1.]).is_err());
    assert!(img.save_pixel(2, [1., 2.], &[1., 2.]).is_err());
    assert_eq!(img.ab, [[0., 0.]; 2]);
    img.ivals.clear();
    assert!(img.save_pixel(0, [1., 2.], &[1., 2.]).is_err());
    for format in [CameraFormat::Binary, CameraFormat::Fits] {
        let mut out = Vec::new();
        assert!(write_raytrace_camera(&mut out, &img, format, true, &[]).is_err());
        assert!(out.is_empty());
    }
}

#[test]
fn nonfinite_fits_keywords_return_an_error_before_the_primary_header() {
    let image = Image::camera(1, 1, 1, 0, 0.).unwrap();
    let mut output = Vec::new();
    for value in [f32::NAN, f32::INFINITY] {
        let key = CameraKeyword {
            name: "FREQ",
            value,
            comment: "frequency",
        };
        assert!(
            write_raytrace_camera(&mut output, &image, CameraFormat::Fits, true, &[key]).is_err()
        );
        assert!(output.is_empty());
    }
}
