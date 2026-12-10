use grtrans_core::FourVector;
use grtrans_physics::models::hotspot::{hotspot_vals, init_hotspot, HotspotState};

#[test]
fn matches_moving_density_and_all_signed_magnetic_field_selectors() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/hotspot_signed_fields.txt").lines();
    let x: Vec<_> = (1..=4)
        .map(|i| {
            let i = i as f64;
            FourVector::flat([
                0.2 * i,
                1.3 + 1.5 * (i - 1.),
                0.77 + 0.18 * i,
                0.1 * (i - 1.),
            ])
        })
        .collect();
    let k = vec![FourVector::flat([1., 0.1, -0.03, 0.02]); 4];
    let mut worst = 0_f64;
    for model in -3..=3 {
        let mut header = lines.next().unwrap().split_whitespace();
        assert_eq!(header.next(), Some("model"));
        assert_eq!(header.next().unwrap().parse::<i32>().unwrap(), model);
        let mut state = HotspotState::default();
        init_hotspot(&mut state, 0.87654321, 5.98765432, 1234.56789, model);
        state.advance(2.1876543);
        assert_eq!(state.tspot, header.next().unwrap().parse::<f64>().unwrap());
        let (n, b, u, spot) = hotspot_vals(&state, &x, &k, 0.998);
        for i in 0..x.len() {
            let expected: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|n| n.parse().unwrap())
                .collect();
            let actual = [&[n[i]][..], &b[i].data, &u[i].data, &spot[i].data].concat();
            assert_eq!(actual.len(), expected.len());
            for (v, e) in actual.into_iter().zip(expected) {
                let diff = (v - e).abs() / e.abs().max(1.);
                assert!(diff < 1e-11, "{model} {i}: {v} vs {e}");
                worst = worst.max(diff);
            }
        }
    }
    eprintln!("364 scalar outputs, maximum scaled difference {worst:e}");
    assert!(lines.next().is_none());
}
