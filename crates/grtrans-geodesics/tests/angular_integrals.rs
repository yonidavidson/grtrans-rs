//! Compare each saved and updated component, including on subsequent samples.
use grtrans_geodesics::geokerr::phitime::{
    calcphitmuasym, calcphitmusym, ellphitmu, LegendreIntegrals, PolarIntegrals,
};

#[test]
fn angular_timing_integrals_reuse_the_fortran_cache() {
    let mut legendre = LegendreIntegrals::default();
    let mut polar = PolarIntegrals::default();
    let mut calls = [0; 3];
    let mut worst = 0_f64;
    let fixture = include_str!("../../../reference/fixtures/fortran/geokerr_angular.txt");
    for line in fixture.lines() {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap();
        let mut numbers = fields.map(|s| s.parse::<f64>().unwrap());
        let mut val = || numbers.next().unwrap();
        let result = match kind {
            "legendre" => {
                let first = val() == 1.;
                if first {
                    legendre = LegendreIntegrals::default();
                }
                let [phi0, phif, m1, n, rf0, rff, rfc] = std::array::from_fn(|_| val());
                legendre = ellphitmu(phi0, phif, m1, n, first, rf0, rff, rfc, legendre);
                calls[0] += 1;
                [
                    legendre.elle0,
                    legendre.ellef,
                    legendre.ellec,
                    legendre.ellpi0,
                    legendre.ellpif,
                    legendre.ellpic,
                    legendre.rdc,
                    legendre.rjc,
                ]
            }
            "polar" => {
                let kind = val() as usize;
                let first = val() == 1.;
                if first {
                    polar = PolarIntegrals::default();
                }
                let evaluate = match kind {
                    1 => calcphitmusym,
                    2 => calcphitmuasym,
                    _ => panic!("invalid root case"),
                };
                let [a, mneg, mpos, mu0, muf, muplus, rf0, rff, rfc] =
                    std::array::from_fn(|_| val());
                polar = evaluate(a, mneg, mpos, mu0, muf, muplus, rf0, rff, rfc, polar, first);
                calls[kind] += 1;
                [
                    polar.phimu0,
                    polar.phimuf,
                    polar.phimum,
                    polar.tmu0,
                    polar.tmuf,
                    polar.tmum,
                    polar.rdc,
                    polar.rjc,
                ]
            }
            other => panic!("invalid record {other}"),
        };
        for value in result {
            let expected = val();
            let err = (value - expected).abs() / expected.abs().max(1.);
            assert!(err < 3e-13, "{value} vs {expected} in {line}");
            worst = worst.max(err);
        }
        assert!(numbers.next().is_none());
    }
    assert_eq!(calls, [300, 20, 20]);
    eprintln!(
        "angular integral calls {calls:?} across {} values, maximum scaled error {worst:e}",
        8 * calls.iter().sum::<usize>()
    );
}
