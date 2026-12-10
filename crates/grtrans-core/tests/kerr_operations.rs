//! Values from reference/upstream/kerr_operations.f90, linked with upstream GRTRANS.
use grtrans_core::{four_vector::FourVector, kerr::*};
use std::collections::BTreeMap;

fn triple((x, y, z): (f64, f64, f64)) -> [f64; 3] {
    [x, y, z]
}

fn frame(v: ComovingOrtho) -> [f64; 5] {
    [v.s2xi, v.c2xi, v.ang, v.g, v.cosne]
}

fn basis(b: ComovingBasis) -> Vec<f64> {
    [b.projected.as_slice(), &b.polarization, &b.wave, &b.field].concat()
}

#[test]
fn reproduces_kerr_geometry_orbits_and_both_frame_conventions() {
    let fixture = include_str!("../../../reference/fixtures/fortran/kerr_operations.txt");
    let cases: Vec<_> = fixture.split("case ").skip(1).collect();
    assert_eq!(cases.len(), 4);
    let mut stdout =
        include_str!("../../../reference/fixtures/fortran/kerr_frame_output.txt").lines();
    let mut worst = [0.0_f64; 2];
    let mut compared = 0;
    for input in cases {
        let mut lines = input.lines();
        let parse = |s: &str| {
            s.split_whitespace()
                .map(|n| n.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let [r, th, a, alpha, beta, mus, su, sm]: [f64; 8] =
            parse(lines.next().unwrap()).try_into().unwrap();
        let mut rows = BTreeMap::new();
        for line in lines {
            let (key, values) = line.split_once(' ').unwrap();
            assert!(rows.insert(key, parse(values)).is_none());
        }
        let metric = blmetric_cov(r, th, a);
        let mu = th.cos();
        let mut k = FourVector::new(calc_nullp(4., 1.1, a, r, mu, su, sm, true, true), metric);
        let ut = calc_u0(&metric, 0.01, 0.002, 0.01);
        let mut u = FourVector::new([ut, ut * 0.01, ut * 0.002, ut * 0.01], metric);
        let mut b = FourVector::new(rows.remove("field").unwrap().try_into().unwrap(), metric);
        let has_projection = rows.contains_key("old_polarization");

        let mut check = |key: &str, actual: &[f64], tol: f64| {
            let expected = rows.remove(key).unwrap();
            assert_eq!(actual.len(), expected.len(), "{key}");
            for (&x, y) in actual.iter().zip(expected) {
                let group = usize::from(tol > 1e-10);
                if y.is_finite() {
                    worst[group] = worst[group].max((x - y).abs() / y.abs().max(1.));
                    compared += 1;
                }
                assert!(
                    (x.is_nan() && y.is_nan()) || (x - y).abs() <= tol * y.abs().max(1.),
                    "a={a} {key}: {x} vs {y} (error {})",
                    (x - y).abs()
                );
            }
        };
        let double = 4e-13;
        let real = 5e-7;
        let (rf, tf, af) = (r as f32, th as f32, a as f32);
        check("cov", &metric.0, double);
        check("con", &blmetric_con(r, th, a).0, double);
        check("cov_real", &blmetric_cov_f32(rf, tf, af).0, real);
        check("con_real", &blmetric_con_f32(rf, tf, af).0, real);
        check("ks", &ksmetric_cov(r, th, 0.4, a).0, double);
        let time = bl2ks_time(r, th, a);
        let phi = bl2ks_phi(r, th, a);
        check("shift", &[time, time, phi, phi], double);
        let (ems, lms, rms) = calc_rms_constants(a);
        check("isco", &[calc_rms(a), ems, lms, rms], real);
        check("flux", &[ledd(rf), krolikc(r, a)], real);
        check("plunge", &calc_plunging_vel(a, r).data, real);
        check("rms_vel", &rms_vel(a, th, r).data, real);
        check(
            "lnrf",
            &triple(lnrf_frame(0.01, 0.002, 0.01, r, a, th)),
            double,
        );
        check(
            "lnrf_inv",
            &triple(lnrf_frame_inv(0.01, 0.002, 0.01, r, a, th)),
            double,
        );
        let (x, y, z) = lnrf_frame_f32(0.01, 0.002, 0.01, rf, af, tf);
        check("lnrf_real", &[x, y, z].map(f64::from), real);
        let (x, y, z) = lnrf_frame_inv_f32(0.01, 0.002, 0.01, rf, af, tf);
        check("lnrf_inv_real", &[x, y, z].map(f64::from), real);
        check(
            "momentum_u_mu",
            &calc_nullp(4., 1.1, a, r, mu, su, sm, false, false),
            double,
        );
        check("momentum_r_theta", &k.data, double);
        check("u0", &[ut], double);
        check("velocity_bl", &uks2ubl(&u, r, a).data, double);
        check("kb_angle", &[calc_kb_ang(&k, &b, &u, r, th, a)], double);
        check(
            "calcg",
            &[calcg(
                1. / r,
                mu,
                4.,
                1.1,
                a,
                1,
                0,
                su,
                sm,
                0.01,
                0.002,
                0.01,
            )],
            double,
        );
        check(
            "transport",
            &triple(transport_perpk(&k, r, th, a, &metric, 0.7, -0.3)),
            double,
        );
        let pol = calc_polvec(r, mu, &k, a, 0.32);
        check("polvec", &pol.data, double);
        let (x, y) = calc_kappapw(a, r, mu, &k, &pol);
        check("kappa", &[x, y], real);
        check(
            "polar_psi",
            &triple(calc_polar_psi(r, mu, 4., a, alpha, beta, 0.8, mus, &k)),
            real,
        );
        let regular = comoving_ortho(r, th, a, alpha, beta, mus, &mut u, &mut b, &mut k);
        check("frame", &frame(regular), double);
        let mut vectors = ComovingBasis::default();
        let regular = comoving_ortho_with_basis(
            r,
            th,
            a,
            alpha,
            beta,
            mus,
            &mut u,
            &mut b,
            &mut k,
            Some(&mut vectors),
        );
        let full = [frame(regular).as_slice(), &basis(vectors)].concat();
        check("core", &full, double);
        check("debug", &full, double);
        let old = comoving_ortho_debug_old(r, th, a, alpha, beta, mus, &mut u, &mut b, &k);
        assert_eq!(has_projection, old.polarization.is_some());
        if let Some((x, y)) = old.polarization {
            check("old_polarization", &[x, y], double);
        }
        check(
            "old",
            &[&[old.angle, old.redshift][..], &basis(old.basis)].concat(),
            double,
        );
        let mut check_output = |label: &str, values: &[f64]| {
            let line = stdout.next().unwrap().trim().strip_prefix(label).unwrap();
            let expected = parse(line);
            assert_eq!(expected.len(), values.len(), "{label}");
            for (&x, y) in values.iter().zip(expected) {
                let err = (x - y).abs() / y.abs().max(1.);
                assert!(err <= double, "{label} {x} vs {y}");
                worst[0] = worst[0].max(err);
                compared += 1;
            }
        };
        if let Some((metric, components)) = old.transported_screen {
            check_output("out", &metric.0);
            check_output("out", &components);
        }
        check_output("aabb:", &old.screen_norm_errors);
        check_output("dot:", &old.projected_field_products);
        assert!(rows.is_empty());
    }
    assert!(stdout.next().is_none());
    eprintln!("{compared} finite values, max error scaled by max(1, abs(reference)): {worst:?}");
}
