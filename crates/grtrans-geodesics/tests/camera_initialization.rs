//! Standard camera outputs of the original geokerr initializer.
use grtrans_geodesics::geokerr::{camera::CameraPixel, initialize_camera_geokerr};

const FIXTURE: &str = include_str!("../../../reference/fixtures/fortran/geokerr_camera.txt");

#[test]
fn defined_camera_outputs_match_fortran() {
    let mut pixels = Vec::<CameraPixel>::new().into_iter();
    let mut resized = 0;
    let mut cameras = [0; 2];
    let mut count = [0; 2];
    let mut worst = [[0_f64; 12]; 2];
    let mut mode = 0;
    for line in FIXTURE.lines() {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap();
        let v: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
        match kind {
            "camera" | "resized" => {
                assert!(pixels.next().is_none());
                resized = usize::from(kind == "resized");
                mode = v[0] as i32;
                let (u0, offset, p) = initialize_camera_geokerr(
                    mode,
                    v[7],
                    v[8],
                    v[9],
                    v[10],
                    v[11],
                    v[1] as i32,
                    v[2] as usize,
                    v[3] as usize,
                    v[4] as usize,
                    0.01,
                    v[6],
                    v[5],
                );
                cameras[resized] += 1;
                count[resized] += 2;
                worst[resized][10] = worst[resized][10].max((u0 - v[12]).abs());
                worst[resized][11] = worst[resized][11].max((offset - v[13]).abs());
                pixels = p.into_iter();
            }
            "pixel" => {
                let p = pixels.next().unwrap();
                let a = [
                    p.alpha,
                    p.beta,
                    p.q2,
                    p.l,
                    p.su,
                    p.sm,
                    p.uf,
                    p.muf,
                    f64::from(p.tpm),
                    f64::from(p.tpr),
                ];
                for (i, (&got, &want)) in a.iter().zip(&v).enumerate() {
                    if (mode == 1 && matches!(i, 7 | 8)) || (mode == 2 && matches!(i, 6 | 9)) {
                        assert_eq!(want, [-123., -124., -125., -126.][i - 6]);
                    } else {
                        assert!(got.is_finite());
                        count[resized] += 1;
                        worst[resized][i] =
                            worst[resized][i].max((got - want).abs() / want.abs().max(1.));
                    }
                }
            }
            "ray" | "raypoint" => continue,
            other => panic!("unexpected {other}"),
        }
    }
    assert!(pixels.next().is_none());
    eprintln!("cameras={cameras:?}, defined outputs={count:?}, max scaled errors={worst:?}");
    assert_eq!(cameras, [224, 56]);
    assert_eq!(count, [11648, 3472]);
    assert!(worst.iter().flatten().all(|&err| err < 2e-14));
}

#[test]
fn signed_equatorial_observer_selects_the_native_ray() {
    use grtrans_geodesics::geokerr::geokerr;
    let mut native = FIXTURE.lines().filter(|line| line.starts_with("ray"));
    let mut worst = 0_f64;
    for mu0 in [-0.0_f64, 0.0_f64] {
        let spin = -0.7;
        let (u0, offset, pixels) =
            initialize_camera_geokerr(2, -4.5, 4.5, -3., 3., 32., 2, 3, 4, 10, 0.01, mu0, spin);
        let px = &pixels[1];
        let ray = geokerr(
            u0, px.uf, 0.01, mu0, px.muf, spin, px.l, px.q2, px.alpha, px.beta, px.tpm, px.tpr,
            px.su, px.sm, 10, offset, true, true, false, 0, 0,
        );
        let mut header = native.next().unwrap().split_whitespace();
        assert_eq!(header.next(), Some("ray"));
        assert_eq!(ray.ncase, header.next().unwrap().parse::<i32>().unwrap());
        assert_eq!(ray.nup, header.next().unwrap().parse::<usize>().unwrap());
        for i in 0..ray.nup {
            let mut fields = native.next().unwrap().split_whitespace();
            assert_eq!(fields.next(), Some("raypoint"));
            let values = [
                ray.ufi[i],
                ray.mufi[i],
                ray.dti[i],
                ray.dphi[i],
                f64::from(ray.tpmi[i]),
                f64::from(ray.tpri[i]),
                ray.lambdai[i],
            ];
            for value in values {
                let expected: f64 = fields.next().unwrap().parse().unwrap();
                assert!(value.is_finite());
                worst = worst.max((value - expected).abs() / expected.abs().max(1.));
            }
        }
    }
    assert!(native.next().is_none());
    eprintln!("equatorial ray histories: max scaled difference {worst:e}");
    assert!(worst < 2e-9);
}
