use grtrans_transfer::{integrate, integrate_scalar, Method};

#[test]
fn lsoda_matches_upstream_histories() {
    const N: usize = 15;
    let data = include_str!("../../../reference/fixtures/fortran/test_lsoda_transfer.txt");
    let mut rows = data.lines();
    for model in 1..=8 {
        let mut s = [0.; N];
        let mut j = [[0.; 4]; N];
        let mut a = [[0.; 4]; N];
        let mut rho = [[0.; 3]; N];
        let mut tau = [0.; N];
        let stiff = if (model - 1) % 4 >= 2 { 400.0 } else { 0.25 };
        for i in 0..N {
            let x = (N - 1 - i) as f64 / (N - 1) as f64;
            s[i] = 2.0 * x + x * x;
            j[i] = [1.0 + 0.75 * x, 0.1 * x, -0.2 * x, 0.03 * (1.0 - x)];
            a[i] = [1.0 + x, 0.04, -0.02, 0.03].map(|v| v * stiff);
            rho[i] = [0.11, -0.21, 0.42].map(|v| v * stiff);
            tau[i] = 12.0 * (1.0 - x);
        }
        j[0] = [0.; 4];
        let neq = if model % 2 == 0 { 4 } else { 1 };
        let method = if model > 4 {
            Method::LsodaSph
        } else {
            Method::Lsoda
        };
        let k: Vec<_> = a
            .iter()
            .zip(rho)
            .map(|(a, r)| [a[0], a[1], a[2], a[3], r[0], r[1], r[2]])
            .collect();
        let (y, nout) = if neq == 4 {
            integrate(method, &s, &j, &k, &tau, 0.01, 0.1, 1e-8, 1e-6)
        } else {
            let (y, nout) = integrate_scalar(
                method,
                &s,
                &j.map(|v| v[0]),
                &a.map(|v| v[0]),
                &tau,
                0.1,
                1e-8,
                1e-6,
            );
            (y.iter().map(|&x| [x, 0., 0., 0.]).collect(), nout)
        };
        assert_eq!(y.len(), N);
        for (i, sample) in y.iter().enumerate() {
            let r: Vec<f64> = rows
                .next()
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect();
            assert_eq!(&r[..3], &[model as f64, nout as f64, i as f64 + 1.0]);
            // Spherical coordinates call the platform trigonometric library
            // at every adaptive step. Bound those histories by the tolerance
            // requested from the upstream solver.
            let (atol, rtol) = if neq == 4 && model > 4 {
                (1e-8, 1e-6)
            } else {
                (1e-12, 2e-7)
            };
            for q in 0..neq {
                let reference = r[q + 3];
                assert!(
                    (sample[q] - reference).abs() <= atol + rtol * reference.abs(),
                    "model {model}, sample {i}, channel {q}: {} vs {reference}",
                    sample[q]
                );
            }
        }
    }
    assert!(rows.next().is_none());
}
