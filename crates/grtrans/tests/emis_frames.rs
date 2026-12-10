//! Fortran frame transformations and optical depth for each absorption column.
use grtrans_physics::emissivity::{invariant_emis, invariant_emis_g2, rotate_emis, Emis};
use grtrans_transfer::calc_opt_depth;

const FIXTURE: &str = include_str!("../../../reference/fixtures/fortran/emis_frames.txt");

struct Reference<'a> {
    lines: std::str::Lines<'a>,
    count: usize,
    worst: f64,
}

impl Reference<'_> {
    fn check(&mut self, stage: &str, values: &[f64]) {
        let mut fields = self.lines.next().unwrap().split_whitespace();
        assert_eq!(fields.next(), Some(stage));
        for &actual in values {
            let expected: f64 = fields.next().unwrap().parse().unwrap();
            let delta = (actual - expected).abs();
            let relative = if expected == 0. {
                delta
            } else {
                delta / expected.abs()
            };
            assert!(relative < 5e-14, "{stage}: {actual:e} vs {expected:e}");
            self.worst = self.worst.max(relative);
            self.count += 1;
        }
        assert!(fields.next().is_none());
    }

    fn check_emission(&mut self, stage: &str, e: &Emis) {
        for (j, k) in e.j.chunks_exact(e.neq).zip(e.kcoef.chunks_exact(e.nk)) {
            self.check(stage, &[j, k].concat());
        }
    }
}

#[test]
fn scalar_and_polarized_frame_transformations() {
    let mut reference = Reference {
        lines: FIXTURE.lines(),
        count: 0,
        worst: 0.,
    };
    let g = [0.25, -1.75, 1., 3.3, 0.72];
    let s = [0.5, 0.1, 0.1, -0.7, -1.5];
    for model in ["BB", "POLSYNCHTH"] {
        let mut e = Emis::select(model);
        e.initialize(5, &g, &[0.; 5], &[1.; 5]);
        for (i, row) in e.j.chunks_exact_mut(e.neq).enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                let sign = if (i + j) % 2 == 0 { 1. } else { -1. };
                *v = sign * ((i + 1) * 8 + j + 1) as f64 / 7.;
            }
        }
        for (i, row) in e.kcoef.chunks_exact_mut(e.nk).enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                let sign = if i % 2 == 0 { -1. } else { 1. };
                *v = sign * ((j + 1) as f64 * 4. - (i + 1) as f64) / 11.;
            }
        }
        if e.neq == 4 {
            rotate_emis(&mut e, &[0., 0.6, -0.8, 1., 0.], &[1., -0.8, 0.6, 0., -1.]);
            reference.check_emission("rotate", &e);
        }
        for j in 0..e.nk {
            let alpha: Vec<_> = e.kcoef.chunks_exact(e.nk).map(|row| row[j]).collect();
            let mut result = vec![(j + 1) as f64];
            result.extend(calc_opt_depth(&s, &alpha));
            reference.check("depth", &result);
        }
        invariant_emis_g2(&mut e, &g);
        reference.check_emission("invariant", &e);
        for p in [-3, 0, 3] {
            invariant_emis(&mut e, &g, p);
            reference.check_emission("intensity", &e);
        }
    }
    let mut e = Emis::select("BB");
    e.initialize(1, &[1.], &[0.], &[1.]);
    for (j, g) in [(1e-290, 1e200), (1e290, 1e-200)] {
        e.j[0] = j;
        e.kcoef[0] = 2.;
        invariant_emis_g2(&mut e, &[g]);
        reference.check_emission("extreme", &e);
    }
    assert!(reference.lines.next().is_none());
    assert_eq!(reference.count, 367);
    eprintln!(
        "{} fields compared, maximum relative error {:e}",
        reference.count, reference.worst
    );
}
