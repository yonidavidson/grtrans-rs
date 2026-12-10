//! GEOR input corrections, inverse radii, turning counts and reusable native work arrays.
use grtrans_geodesics::geokerr::radial::{geor, GeorInputs};

const DATA: &str = include_str!("../../../reference/fixtures/fortran/geokerr_inverse.txt");

#[test]
fn inverse_radius_and_saved_quantities() {
    let mut lines = DATA
        .lines()
        .filter(|line| line.starts_with("ray ") || line.starts_with("sample "))
        .peekable();
    let mut classifications = [0; 9];
    let mut worst = 0_f64;
    let mut rays = 0;
    while let Some(header) = lines.next() {
        let mut fields = header.split_whitespace();
        assert_eq!(fields.next(), Some("ray"));
        let id: i32 = fields.next().unwrap().parse().unwrap();
        let timing = fields.next().unwrap() == "1";
        let [mut u0, mut uf, mu0, a, l, q2, su, sm, tpm, tpr] =
            std::array::from_fn(|_| fields.next().unwrap().parse::<f64>().unwrap());
        let mut tpr = tpr as i32;
        let mut first = true;
        let mut saved = GeorInputs::default();
        rays += 1;
        while lines.peek().is_some_and(|line| line.starts_with("sample ")) {
            let mut sample = lines
                .next()
                .unwrap()
                .split_whitespace()
                .skip(1)
                .map(|s| s.parse::<f64>().unwrap());
            let muf = sample.next().unwrap();
            let result = geor(
                u0,
                uf,
                mu0,
                muf,
                a,
                l,
                l * l,
                q2,
                tpm as i32,
                tpr,
                su,
                sm,
                &saved,
                timing,
                first,
            );
            let values = [
                result.u0,
                result.uf,
                result.iu,
                f64::from(result.ncase),
                f64::from(result.tpr),
                result.h1,
                result.u1,
                result.u2,
                result.u3,
                result.u4,
                result.rffu0,
                result.rffu1,
                result.rffmu1,
                result.rffmu2,
                result.rffmu3,
                result.iu0,
                result.i1mu,
                result.i3mu,
            ];
            for (slot, value) in values.into_iter().enumerate() {
                let want = sample.next().unwrap();
                let err = (value - want).abs() / want.abs().max(1.);
                assert!(
                    err <= 3e-10,
                    "case {id}, timing={timing}, first={first}, column {slot}: {value} vs {want}"
                );
                worst = worst.max(err);
            }
            assert!(sample.next().is_none());
            first = false;
            classifications[result.ncase as usize] += 1;
            saved = result.cache();
            u0 = result.u0;
            uf = result.uf;
            tpr = result.tpr;
        }
    }
    eprintln!("rays={rays}, case counts {classifications:?}, max scaled difference {worst:e}");
    assert_eq!(rays, 38);
    assert_eq!(classifications, [4, 24, 24, 16, 0, 24, 8, 32, 8]);
}

#[test]
fn inversion_updates_the_following_ray_steps() {
    use grtrans_geodesics::geokerr::geokerr;
    let mut history = DATA.lines().filter(|line| {
        line.starts_with("history ") || line.starts_with("radial ") || line.starts_with("point ")
    });
    let mut worst = 0_f64;
    for _ in 0..6 {
        let mut header = history.next().unwrap().split_whitespace();
        let inverse = header.next() == Some("history");
        let [start, uf0, anchor, mu0, a, l, q2, su, sm, muf, u0, uf, case, tpm, tpr, n] =
            std::array::from_fn(|_| header.next().unwrap().parse::<f64>().unwrap());
        let ray = geokerr(
            start,
            uf0,
            anchor,
            mu0,
            if inverse { muf } else { 0. },
            a,
            l,
            q2,
            0.,
            sm,
            0,
            0,
            su,
            sm,
            4,
            0.5,
            true,
            inverse,
            false,
            0,
            0,
        );
        assert_eq!(
            (ray.ncase, ray.tpm, ray.tpr, ray.nup),
            (case as i32, tpm as i32, tpr as i32, n as usize)
        );
        assert!(
            (ray.u0 - u0).abs() < 2e-13 && (ray.uf - uf).abs() < 2e-12,
            "case {case}: u0={} vs {u0}, uf={} vs {uf}",
            ray.u0,
            ray.uf
        );
        for i in 0..ray.nup {
            let mut row = history.next().unwrap().split_whitespace();
            assert_eq!(row.next(), Some("point"));
            for value in [
                ray.ufi[i],
                ray.mufi[i],
                ray.dti[i],
                ray.dphi[i],
                f64::from(ray.tpmi[i]),
                f64::from(ray.tpri[i]),
                ray.lambdai[i],
            ] {
                let want: f64 = row.next().unwrap().parse().unwrap();
                let err = (value - want).abs() / want.abs().max(1.);
                assert!(err < 3e-10, "case {case}, point {i}: {value} vs {want}");
                worst = worst.max(err);
            }
            assert!(row.next().is_none());
        }
    }
    assert!(history.next().is_none());
    eprintln!("six ray histories, max scaled error {worst:e}");
}
