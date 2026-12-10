use grtrans_physics::electron_heating::*;

fn compare<const N: usize>(
    actual: [f64; N],
    expected: &[f64],
    worst: &mut [f64; N],
    finite: &mut [usize; N],
    line: &str,
) {
    assert_eq!(expected.len(), N);
    for (channel, (value, &reference)) in actual.into_iter().zip(expected).enumerate() {
        if reference.is_nan() {
            assert!(value.is_nan(), "{line}, channel {channel}");
        } else if reference.is_infinite() {
            assert_eq!(value, reference, "{line}, channel {channel}");
        } else {
            assert!(value.is_finite(), "{line}, channel {channel}");
            let error = (value - reference).abs() / reference.abs().max(1.);
            assert!(
                error < 3e-14,
                "{line}, channel {channel}, scaled error {error:e}"
            );
            worst[channel] = worst[channel].max(error);
            finite[channel] += 1;
        }
    }
}

#[test]
fn electron_prescriptions_match_native_fluid_module() {
    let mut worst = [0_f64; 6];
    let mut finite = [0; 6];
    let mut total = 0;
    for line in include_str!("../../../reference/fixtures/fortran/electron_heating.txt").lines() {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let (low, high, alpha, gmin, p1) = (v[3], v[4], v[5], v[6], v[7]);
        let (rho, p, u, b, kel) = (
            v[9] as f32,
            v[10] as f32,
            v[11] as f32,
            v[12] as f32,
            v[13] as f32,
        );
        let actual = [
            monika_e(p, b, low, high),
            monika_e_orig(rho, p, b, low, high),
            charles_e(rho, p, u, b, low, high),
            ressler_e(rho, kel),
            werner_e(rho, b),
            nonthermale_b2(alpha, gmin, p1, v[14], v[15]),
        ];
        assert_eq!(v.len(), 22);
        compare(actual, &v[16..], &mut worst, &mut finite, line);
        total += actual.len();
    }
    eprintln!("{total} components, finite {finite:?}, maximum scaled errors {worst:?}");
    assert_eq!(total, 432);
    assert_eq!(finite, [68, 68, 64, 68, 60, 72]);
}

#[test]
fn thickdisk_and_mb09_conversion_match_original_vacuum_and_plasma_cells() {
    use grtrans_physics::{
        models::{mb09, thickdisk},
        Fluid, SourceParams,
    };
    let mut worst = [0_f64; 4];
    let mut finite = [0; 4];
    let mut total = 0;
    for line in
        include_str!("../../../reference/fixtures/fortran/thickdisk_mb09_conversion.txt").lines()
    {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(v.len(), 17);
        let sp = SourceParams {
            mbh: v[3],
            mdot: v[4],
            muval: v[5],
            gminval: v[6],
            jetalphaval: v[7],
            p1: v[8],
            p2: v[9],
            ..SourceParams::default()
        };
        let mut f = Fluid::empty();
        f.npts = 1;
        f.rho = vec![v[10] as f32];
        f.p = vec![v[11] as f32];
        f.bmag = vec![v[12] as f32];
        let (n, nth, b, t) = match v[0] as usize {
            1 => thickdisk::convert_fluidvars(&f, &sp),
            2 => mb09::convert_fluidvars(&f, &sp),
            _ => unreachable!(),
        };
        if f.rho[0] == 0. {
            let camera = if v[0] == 1. {
                thickdisk::convert(&f, &sp)
            } else {
                mb09::convert(&f, &sp)
            };
            assert_eq!(
                [camera.0[0], camera.1[0], camera.2[0], camera.3[0]],
                [0.; 4]
            );
        }
        let actual = [n[0], nth[0], b[0], t[0]];
        compare(actual, &v[13..], &mut worst, &mut finite, line);
        total += actual.len();
    }
    eprintln!("{total} conversion components, finite {finite:?}, maximum scaled errors {worst:?}");
    assert_eq!(total, 576);
    assert_eq!(finite, [144, 140, 128, 120]);
}
