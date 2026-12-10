//! Compare opacity column selection before and after releasing per-ray parameters.
use grtrans_physics::emissivity::{calc_emissivity, Emis, EmisParams};

const ACTIVE: &str = include_str!("../../../reference/fixtures/fortran/emis_params.txt");
const HISTORICAL: &str = include_str!("../../../reference/fixtures/fortran/emis_params_old.txt");

fn flags(mask: usize) -> [bool; 7] {
    std::array::from_fn(|column| mask & (1 << column) != 0)
}

#[test]
fn parameter_lifecycle_matches_both_fortran_modules() {
    for (legacy, fixture, count) in [(false, ACTIVE, 128), (true, HISTORICAL, 4)] {
        let mut e = Emis::select("BBPOL");
        e.initialize(1, &[1.], &[1.], &[1.]);
        e.tcgs = vec![1e8];
        let mut params = EmisParams {
            nfreq_tab: 2,
            freq_tab: vec![10., 20.],
            otherargs: (!legacy).then(|| vec![7., 11.]),
            ..Default::default()
        };
        let mut rows = fixture.lines();
        for mask in 0..count {
            let points = mask % 4;
            params.initialize(points, if legacy { [true; 7] } else { flags(mask) });
            params.gmin.fill(1.);
            params.mu.fill(0.5);
            for pass in 1..=2 {
                if pass == 2 {
                    params.release();
                }
                let (cutoffs, ratios) = (params.gmin.len(), params.mu.len());
                assert_eq!(cutoffs, ratios);
                e.kcoef.fill(-71.);
                if legacy {
                    e.calc_emissivity(&[2e10]);
                } else {
                    calc_emissivity(&[2e10], &mut e, &params);
                }
                let selected = if legacy {
                    [true; 7]
                } else {
                    params.coefficient_mask.unwrap()
                };
                let updated = e
                    .kcoef
                    .iter()
                    .enumerate()
                    .fold(0, |bits, (i, &x)| bits | (usize::from(x != -71.) << i));
                let row: Vec<usize> = rows
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(&row[..3], &[mask, pass, points]);
                // An allocated zero-length Fortran array and an empty Rust vector
                // both expose zero elements. Compare each ray array's length.
                if points > 0 {
                    assert_eq!(row[3] & 1 != 0, !params.gmin.is_empty());
                    assert_eq!(row[3] & 2 != 0, !params.mu.is_empty());
                }
                assert_eq!(row[4], cutoffs + ratios);
                assert_eq!(flags(row[5]), selected);
                assert_eq!(row[6], updated);
                assert_eq!(params.freq_tab, [10., 20.]);
                assert_eq!(params.nfreq_tab, 2);
                assert_eq!(
                    params.otherargs.as_deref(),
                    (!legacy).then_some(&[7., 11.][..])
                );
                let retained = params.nfreq_tab as f64
                    + params.freq_tab.iter().sum::<f64>()
                    + params
                        .otherargs
                        .as_deref()
                        .unwrap_or_default()
                        .iter()
                        .sum::<f64>();
                assert_eq!(retained, row[7] as f64);
            }
        }
        assert!(rows.next().is_none());
    }
}
