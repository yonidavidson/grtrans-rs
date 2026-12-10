//! High-level geodesic allocation, camera setup, time sampling and ray construction.
use grtrans::run::initialize_geo_tabs;
use grtrans_geodesics::rays::{initialize_geodesic, initialize_pixels};

#[test]
fn pixel_lifecycle_and_four_vectors() {
    let mut records = include_str!("../../../reference/fixtures/fortran/geodesic_camera.txt")
        .lines()
        .take_while(|line| !line.starts_with("file "));
    let mut max_error = 0_f64;
    let mut count = 0;
    let mut cameras = 0;
    let mut rays = 0;
    let mut samples = 0;
    while let Some(header) = records.next() {
        let mut parts = header.split_whitespace();
        assert_eq!(parts.next(), Some("camera"));
        let mode = parts.next().unwrap().parse().unwrap();
        let grid = parts.next().unwrap().parse().unwrap();
        let nup = parts.next().unwrap().parse().unwrap();
        let mut a = initialize_pixels(
            true,
            mode,
            0.5,
            0.083,
            0.8,
            0.01,
            0.2,
            16.,
            grid,
            if grid == 1 { 1. } else { -7. },
            7.,
            -4.5,
            4.5,
            2,
            3,
            nup,
        );
        let mut check = |value: f64, want: &str| {
            let reference: f64 = want.parse().unwrap();
            let err = (value - reference).abs() / reference.abs().max(1.);
            assert!(
                err < 3e-8,
                "grid {grid}, mode {mode}, nup {nup}: {value} vs {reference}"
            );
            max_error = max_error.max(err);
            count += 1;
        };
        for field in [
            a.u0,
            a.offset,
            f64::from(a.usegeor),
            f64::from(a.phit),
            f64::from(a.mufill),
            a.kext as f64,
            a.next as f64,
        ] {
            check(field, parts.next().unwrap());
        }
        assert!(parts.next().is_none());
        for i in 0..6 {
            a.t0[i] = 0.125 * (i + 1) as f64;
            if nup == 1 {
                initialize_geo_tabs(&mut a, i..i + 1);
            }
            let (ray, status) = initialize_geodesic(&a, i);
            let mut p = records.next().unwrap().split_whitespace();
            assert_eq!(p.next(), Some("pixel"));
            for v in [
                (i + 1) as f64,
                f64::from(status),
                ray.npts as f64,
                a.t0[i],
                ray.phi0,
                ray.alpha,
                ray.beta,
                ray.l,
                ray.q2,
                ray.su,
                ray.sm,
            ] {
                check(v, p.next().unwrap());
            }
            assert!(p.next().is_none());
            for j in 0..ray.npts {
                let mut p = records.next().unwrap().split_whitespace();
                assert_eq!(p.next(), Some("sample"));
                for v in ray.x[j]
                    .data
                    .into_iter()
                    .chain(ray.k[j].data)
                    .chain(ray.x[j].metric.0)
                    .chain(ray.k[j].metric.0)
                    .chain([
                        ray.lambda[j],
                        f64::from(ray.tpmarr[j]),
                        f64::from(ray.tprarr[j]),
                    ])
                {
                    check(v, p.next().unwrap());
                }
                assert!(p.next().is_none());
                samples += 1;
            }
            rays += 1;
        }
        cameras += 1;
    }
    eprintln!("{cameras} cameras, {rays} rays, {samples} samples, {count} fields; max scaled difference {max_error:e}");
    assert_eq!((cameras, rays, samples, count), (6, 36, 300, 9738));
}

#[test]
fn file_backed_rays_keep_the_original_status_and_fractional_turns() {
    use grtrans_geodesics::tabulated::TabulatedRay;
    use std::io::Cursor;
    let camera = initialize_pixels(
        false, 2, 0.5, 0.083, 0.8, 0.01, 0.2, 16., 2, -7., 7., -4.5, 4.5, 2, 1, 1,
    );
    assert_eq!((camera.pixels.len(), camera.t0.len()), (2, 2));
    let mut source=Cursor::new("12 -2 3\n.1 .3 -2 .4 0 0 .25\n.2 .2 3 .5 .4 1 1.5\n.3 .1 4 .6 1 1 2\n-8 4 1\n-.25 .2 3 .5 0 1 0\n");
    let mut native = include_str!("../../../reference/fixtures/fortran/geodesic_camera.txt")
        .lines()
        .skip_while(|line| !line.starts_with("file "));
    for _ in &camera.pixels {
        let ray = TabulatedRay::read(&mut source).unwrap();
        let mut header = native.next().unwrap().split_whitespace();
        assert_eq!(header.next(), Some("file"));
        for v in [
            f64::from(ray.status()),
            ray.x.len() as f64,
            ray.alpha,
            ray.beta,
        ] {
            assert_eq!(v, header.next().unwrap().parse::<f64>().unwrap());
        }
        assert!(header.next().is_none());
        for (i, point) in ray.x.iter().enumerate() {
            let mut row = native.next().unwrap().split_whitespace();
            assert_eq!(row.next(), Some("record"));
            for v in point.iter().copied().chain([
                ray.lambda[i],
                ray.polar_turns[i],
                ray.radial_turns[i],
            ]) {
                assert!((v - row.next().unwrap().parse::<f64>().unwrap()).abs() < 3e-15);
            }
            assert!(row.next().is_none());
        }
    }
    assert!(native.next().is_none());
}
