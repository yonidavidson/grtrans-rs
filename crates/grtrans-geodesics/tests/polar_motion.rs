//! Local comparisons with the original geokerr polar motion and quadrature routines.
use grtrans_geodesics::geokerr::{
    elliptic::asech,
    findmroots,
    imu::{calcimuasym, calcimuasymf, calcimusym, calcimusymf},
    indep_muf,
    special::{gauleg_into, sncndn},
};

#[test]
fn polar_motion_helpers_match_native() {
    let mut grids = Vec::new().into_iter();
    let mut counts = [0; 6];
    let mut worst = [0_f64; 6];
    let mut wrong_signs = 0;
    for line in include_str!("../../../reference/fixtures/fortran/geokerr_polar.txt").lines() {
        let mut fields = line.split_whitespace();
        let tag = fields.next().unwrap();
        let v: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
        let (group, actual, expected) = match tag {
            "roots" => {
                let (a, b) = findmroots(v[0], v[1], v[2], v[3]);
                (0, vec![a, b], &v[4..])
            }
            "sample" => {
                let (mu, tpm) = indep_muf(
                    -0.75,
                    0.75,
                    v[0],
                    v[1],
                    v[2] as i32,
                    v[3] as i32,
                    v[4],
                    v[5] as i32,
                    v[6] as i32,
                    v[7],
                );
                (1, vec![mu, f64::from(tpm)], &v[8..])
            }
            "integral" => {
                let (a, mneg, mpos, mu, upper) = (v[1], v[2], v[3], v[4], v[5]);
                let initial = if v[0] == 1. {
                    calcimuasym(a, mneg, mpos, mu, upper)
                } else {
                    calcimusym(a, mneg, mpos, mu, upper)
                };
                let endpoint = if v[0] == 1. {
                    calcimuasymf(a, mneg, mpos, mu, upper, initial.imum)
                } else {
                    calcimusymf(a, mneg, mpos, mu, upper, initial.imum)
                };
                assert_eq!(endpoint.imum, initial.imum);
                (
                    2,
                    vec![
                        initial.imu0,
                        initial.imum,
                        initial.rf0,
                        initial.rfc,
                        endpoint.imu0,
                        endpoint.rf0,
                    ],
                    &v[6..],
                )
            }
            "jacobi" => {
                let (sn, cn, dn) = sncndn(v[0], v[1]);
                (3, vec![sn, cn, dn], &v[2..])
            }
            "asech" => (4, vec![asech(v[0])], &v[1..]),
            "grid" => {
                assert!(grids.next().is_none());
                let n = v[0] as usize;
                let mut x = vec![-81.25; n + 3];
                let mut w = vec![-91.5; n + 3];
                gauleg_into(v[1], v[2], n, &mut x, &mut w);
                grids = x.into_iter().zip(w).collect::<Vec<_>>().into_iter();
                continue;
            }
            "point" => {
                let (x, w) = grids.next().unwrap();
                (5, vec![x, w], &v[..])
            }
            unknown => panic!("unknown record {unknown}"),
        };
        assert_eq!(actual.len(), expected.len());
        for (value, &want) in actual.iter().zip(expected) {
            counts[group] += 1;
            if want.is_nan() {
                assert!(value.is_nan(), "{line}");
            } else {
                assert!(value.is_finite(), "{line}");
                if group == 0
                    && *value == 0.
                    && want == 0.
                    && value.is_sign_negative() != want.is_sign_negative()
                {
                    wrong_signs += 1;
                }
                worst[group] = worst[group].max((value - want).abs() / want.abs().max(1.));
            }
        }
    }
    assert!(grids.next().is_none());
    eprintln!(
        "comparisons {counts:?}, max scaled error {worst:?}, signed zero differences {wrong_signs}"
    );
    assert_eq!(counts, [288, 1768, 360, 147, 7, 444]);
    assert_eq!(wrong_signs, 0);
    assert!(worst.into_iter().all(|error| error < 2e-13));
}
