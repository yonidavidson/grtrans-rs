//! Equal-root radial integrals and the azimuth convention at a pole crossing.
use grtrans_geodesics::geokerr::{
    elliptic::{phifnkerr, tfnkerr},
    geomu::{geomu, GeomuInputs},
    phitime::{geophitime, PhitimeState},
};

const FIXTURE: &str = include_str!("../../../reference/fixtures/fortran/geokerr_critical.txt");

fn rows<const N: usize>(kind: &str) -> impl Iterator<Item = [f64; N]> + '_ {
    FIXTURE.lines().filter_map(move |line| {
        let mut fields = line.split_whitespace();
        (fields.next() == Some(kind)).then(|| {
            let row = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
            assert!(fields.next().is_none());
            row
        })
    })
}

#[test]
fn equal_root_phi_and_time() {
    let mut totals = [0; 3];
    let mut worst = 0_f64;
    for [u0, uf, u1, u2, l, a, phi, time] in rows("critical") {
        for (value, expected) in [
            (phifnkerr(uf, u1, u2, l, a), phi),
            (tfnkerr(u0, uf, u1, u2, l, a), time),
        ] {
            if expected.is_nan() {
                assert!(value.is_nan());
                totals[2] += 1;
            } else if expected.is_infinite() {
                assert_eq!(value, expected);
                totals[1] += 1;
            } else {
                let error = (value - expected).abs() / expected.abs().max(1.);
                assert!(
                    error < 3e-12,
                    "u0={u0}, uf={uf}, l={l}, a={a}: {value} vs {expected}"
                );
                worst = worst.max(error);
                totals[0] += 1;
            }
        }
    }
    eprintln!("finite, infinite, NaN counts {totals:?}, max scaled error {worst:e}");
    assert_eq!(totals, [1440, 348, 12]);
}

#[test]
fn schwarzschild_pole_crossing() {
    let mut native = rows("polar");
    let mut worst = 0_f64;
    for a in [-0.0_f64, 0.0] {
        let mut roots = GeomuInputs::first();
        let mut state = PhitimeState::default();
        let mut tpm = 0;
        for i in 0..5 {
            let [spin, uf, ncase, polar, radial, muf, iu, phimu, phiu, tmu, tu, lambda] =
                native.next().unwrap();
            assert_eq!(spin.to_bits(), a.to_bits());
            let first = i == 0;
            let r = geomu(
                0.01, uf, 0.999, 0., a, 0., 0., 26., tpm, 0, 1., 1., &roots, true, first,
            );
            roots = r.cache;
            tpm = r.tpm;
            assert_eq!(
                (r.ncase, r.tpm, r.tpr),
                (ncase as i32, polar as i32, radial as i32)
            );
            let p = geophitime(
                0.01, r.uf, 0.999, r.muf, a, 0., 0., 26., r.tpm, r.tpr, 1., 1., r.iu, r.h1, r.u1,
                r.u2, r.u3, r.u4, r.rffu0, r.rffu1, r.rffmu1, r.rffmu2, r.rffmu3, r.ncase, &state,
                first,
            );
            state = p.state;
            for (value, expected) in [
                (r.muf, muf),
                (r.iu, iu),
                (p.phimu, phimu),
                (p.phiu, phiu),
                (p.tmu, tmu),
                (p.tu, tu),
                (p.lambda, lambda),
            ] {
                let error = (value - expected).abs();
                assert!(error < 3e-10, "spin={a:?}, uf={uf}: {value} vs {expected}");
                worst = worst.max(error);
            }
        }
    }
    assert!(native.next().is_none());
    eprintln!("maximum absolute ray error {worst:e}");
}
