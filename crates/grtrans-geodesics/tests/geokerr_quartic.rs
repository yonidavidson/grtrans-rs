//! Direct tests of the native radial integrals and a cached four-real-root ray.
use grtrans_geodesics::geokerr::elliptic::{
    ellcubiccomplex, ellcubicreal, elldoublecomplex, ellquarticcomplex, ellquarticreal,
};
use grtrans_geodesics::geokerr::geomu::{geomu, GeomuInputs};
use grtrans_geodesics::geokerr::phitime::{geophitime, PhitimeState};

fn rows<const N: usize>(fixture: &str) -> impl Iterator<Item = [f64; N]> + '_ {
    fixture.lines().skip(1).map(|line| {
        line.split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap()
    })
}

#[test]
fn compare_radial_integrals() {
    let data = include_str!("../../../reference/fixtures/fortran/geokerr_integrals.txt");
    let mut rf = f64::NAN;
    let mut max_error = 0.0_f64;
    assert_eq!(rows::<6>(data).count(), 30);
    for [kernel, exponent, y, x, reference, reference_rf] in rows(data) {
        let k = kernel as usize;
        let mut p = [-1; 5];
        if k <= 2 {
            p[3] = exponent as i32;
            p[4] = 0;
        } else {
            p[4] = exponent as i32;
        }
        if exponent == 0.0 {
            rf = f64::NAN;
        }
        let value = match k {
            1 => ellcubicreal(&p, 1., 1., 2., 1., 3., -1., 4., 1., &mut rf, y, x),
            2 => ellcubiccomplex(&p, 1., 1., 4., 1., 2., 0.5, 1., &mut rf, y, x),
            3 => ellquarticreal(&p, 1., 1., 2., 1., 3., -1., 4., 1., 5., 1., &mut rf, y, x),
            4 => ellquarticcomplex(&p, 1., 1., 4., 1., 5., 1., 2., 0.5, 1., &mut rf, y, x),
            5 => elldoublecomplex(&p, 2., 0.5, 1., 3., -0.4, 1., 5., 1., &mut rf, y, x),
            _ => panic!("unexpected kernel {k}"),
        };
        for (actual, expected) in [(value, reference), (rf, reference_rf)] {
            let error = (actual - expected).abs();
            assert!(
                error < 2e-13,
                "kernel {k}, exponent {exponent}: {actual} vs {expected}"
            );
            max_error = max_error.max(error);
        }
    }
    eprintln!("maximum absolute integral and RF difference {max_error:e}");
}

#[test]
fn case_seven_ray_through_polar_turn() {
    let data = include_str!("../../../reference/fixtures/fortran/geokerr_quartic_ray.txt");
    let mut roots = GeomuInputs::first();
    let mut state = PhitimeState::default();
    let mut tpm = 0;
    let mut max_error = 0.0_f64;
    assert_eq!(rows::<11>(data).count(), 5);
    for (i, [uf, ncase, polar, radial, muf, iu, phimu, phiu, tmu, tu, lambda]) in
        rows(data).enumerate()
    {
        let first = i == 0;
        let r = geomu(
            0.01, uf, 0.2, 0.0, 0.9, 6., 36., 4., tpm, 0, 1., 1., &roots, true, first,
        );
        roots = r.cache;
        tpm = r.tpm;
        assert_eq!(
            (r.ncase, r.tpm, r.tpr),
            (ncase as i32, polar as i32, radial as i32)
        );
        let phit = geophitime(
            0.01, r.uf, 0.2, r.muf, 0.9, 6., 36., 4., r.tpm, r.tpr, 1., 1., r.iu, r.h1, r.u1, r.u2,
            r.u3, r.u4, r.rffu0, r.rffu1, r.rffmu1, r.rffmu2, r.rffmu3, r.ncase, &state, first,
        );
        state = phit.state;
        for (actual, expected) in [
            (r.muf, muf),
            (r.iu, iu),
            (phit.phimu, phimu),
            (phit.phiu, phiu),
            (phit.tmu, tmu),
            (phit.tu, tu),
            (phit.lambda, lambda),
        ] {
            let error = (actual - expected).abs();
            assert!(error < 2e-10, "endpoint {uf}: {actual} vs {expected}");
            max_error = max_error.max(error);
        }
    }
    eprintln!("maximum absolute ray difference {max_error:e}");
}
