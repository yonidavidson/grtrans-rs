use grtrans_physics::models::{powerlaw::*, sariaf::*, sphacc::sphacc_vals, toy::*};
use grtrans_physics::sphacc_tables::{RVALS, TVALS, UVALS, VVALS};

fn parameters(config: usize) -> (PowerlawState, SariafState) {
    let mut power = PowerlawState::default();
    let mut riaf = SariafState::default();
    match config {
        1 | 5 => {}
        2 => {
            init_powerlaw(
                &mut power, 12., 16., 20., 0.75, 18., 1.5, -0.5, 4., 16., -0.5, 0.5, 0.25, -2.,
            );
            init_sariaf(&mut riaf, 12., 16., 20., 0.75, 18., 1);
        }
        3 => {
            power = PowerlawState {
                n0: 0.,
                pnth: -1.5,
                phiin: -0.4,
                thin: 0.25,
                ..power
            };
            riaf = SariafState {
                n0: 0.,
                bl06: 2,
                ..riaf
            };
        }
        4 => {
            power = PowerlawState {
                pn: -1.,
                pt: 0.5,
                rin: 16.,
                rout: 8.,
                phiin: 0.4,
                ..power
            };
            riaf = SariafState {
                pnth: -1.5,
                beta: 4.,
                bl06: 1,
                ..riaf
            };
        }
        _ => unreachable!(),
    }
    (power, riaf)
}

fn scaled_error(actual: f64, reference: f64) -> f64 {
    if reference.is_nan() {
        assert!(actual.is_nan());
        return 0.;
    }
    if reference.is_infinite() {
        assert_eq!(actual, reference);
        return 0.;
    }
    assert!(actual.is_finite());
    (actual - reference).abs() / reference.abs().max(1.)
}

#[test]
fn powerlaw_and_sariaf_profiles_match_native_optional_inputs_and_cutoffs() {
    let mut counts = [0; 2];
    let mut largest = [0.0f64; 2];
    for line in include_str!("../../../reference/fixtures/fortran/analytic_profiles.txt").lines() {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap();
        let model = fields.next().unwrap().parse::<usize>().unwrap();
        let config = fields.next().unwrap().parse().unwrap();
        let (p, s) = parameters(config);
        let values: Vec<f32> = fields.map(|v| v.parse().unwrap()).collect();
        if kind == "state" {
            if model == 1 {
                assert_eq!(
                    values,
                    [
                        p.n0, p.t0, p.nnth0, p.pnth, p.beta, p.pn, p.pt, p.rin, p.rout, p.thin,
                        p.thout, p.phiin, p.phiout
                    ]
                );
            } else {
                assert_eq!(values, [s.n0, s.t0, s.nnth0, s.pnth, s.beta, s.bl06 as f32]);
            }
            continue;
        }
        assert_eq!(kind, "sample");
        let (a, u, mu) = (values[2], [values[3]], [values[4]]);
        let (n, t, b, vr, vth, omega, nth) = match model {
            1 => powerlaw_vals(&p, &u, &mu),
            2 => {
                assert_eq!(s.bl06 as f32, values[1]);
                sariaf_vals(&s, a, &u, &mu)
            }
            _ => unreachable!(),
        };
        assert_eq!(values.len(), 12);
        for (actual, reference) in [n, t, b, vr, vth, omega, nth].iter().zip(&values[5..]) {
            let err = scaled_error(actual[0] as f64, *reference as f64);
            assert!(err < 4e-7, "{line} (error {err:e})");
            largest[model - 1] = largest[model - 1].max(err);
            counts[model - 1] += 1;
        }
    }
    assert_eq!(counts, [1680, 1680]);
    eprintln!("POWERLAW and SARIAF max scaled errors {largest:?}");
}

#[test]
fn spherical_tables_and_toy_cutoffs_match_native_calls() {
    let mut counts = [0; 4];
    let mut largest_sph = [0.0f64; 4];
    let mut largest_toy = 0.0f64;
    let mut toy = ToyState::default();
    let mut radii = [Vec::new(), Vec::new()];
    let mut spherical = [Vec::new(), Vec::new()];
    for line in
        include_str!("../../../reference/fixtures/fortran/spherical_toy_profiles.txt").lines()
    {
        let mut fields = line.split_whitespace();
        let kind = fields.next().unwrap();
        let index: usize = fields.next().unwrap().parse().unwrap();
        let v: Vec<f64> = fields.map(|v| v.parse().unwrap()).collect();
        match kind {
            "velocity" | "temperature" => {
                let (x, y) = if kind == "velocity" {
                    (UVALS[index - 1], VVALS[index - 1])
                } else {
                    (RVALS[index - 1], TVALS[index - 1])
                };
                assert_eq!([x as f32, y as f32], [v[0] as f32, v[1] as f32], "{line}");
                counts[0] += 2;
            }
            "sphacc" => {
                radii[index - 1].push(v[1] as f32);
                spherical[index - 1].push([v[2] as f32, v[3] as f32, v[4] as f32, v[5] as f32]);
            }
            "toy_state" => {
                init_toy(
                    &mut toy,
                    5. - index as f64,
                    4.,
                    2. - index as f64,
                    index as i32 - 2,
                );
                assert_eq!(v, [toy.n0, toy.h, toy.l0, f64::from(toy.which)]);
                counts[2] += 4;
            }
            "toy" => {
                let (n, l) = toy_vals(&toy, 0.875 * (index as f64 - 2.), &[v[1]], &[v[2]]);
                for (actual, expected) in [(n[0], v[3]), (l[0], v[4])] {
                    let err = scaled_error(actual, expected);
                    largest_toy = largest_toy.max(err);
                    assert!(err < 3e-14, "{line}");
                    counts[3] += 1;
                }
            }
            _ => unreachable!(),
        }
    }
    for (u, expected) in radii.iter().zip(spherical) {
        let (n, b, t, ur) = sphacc_vals(u);
        for (i, row) in expected.into_iter().enumerate() {
            for (j, actual) in [n[i], b[i], t[i], ur[i]].into_iter().enumerate() {
                let err = scaled_error(f64::from(actual), f64::from(row[j]));
                largest_sph[j] = largest_sph[j].max(err);
                assert!(
                    err < 3e-7,
                    "inverse radius {}, output {j}, error {err:e}",
                    u[i]
                );
                counts[1] += 1;
            }
        }
    }
    assert_eq!(counts, [1918, 1320, 12, 72]);
    eprintln!("SPHACC max scaled errors {largest_sph:?}, TOY {largest_toy:e}");
}
