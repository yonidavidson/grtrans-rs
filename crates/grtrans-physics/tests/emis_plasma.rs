//! Active and historical Fortran assignment with every destination preseeded.
use grtrans_physics::emissivity::{Emis, PlasmaInputs};

fn seed(count: usize, offset: usize) -> Vec<f64> {
    (1..=count).map(|i| -((offset + i) as f64)).collect()
}

#[test]
fn plasma_assignment_preserves_unselected_fields() {
    let active = include_str!("../../../reference/fixtures/fortran/emis_plasma.txt");
    let historical = include_str!("../../../reference/fixtures/fortran/emis_plasma_old.txt");
    for (legacy, data, expected_models) in [(false, active, 22), (true, historical, 12)] {
        let rows: Vec<_> = data.lines().collect();
        assert_eq!(rows.len(), 2 * expected_models);
        for pair in rows.as_chunks::<2>().0 {
            let name = pair[0].split_whitespace().next().unwrap();
            let mut e = Emis::select(name);
            e.npts = 3;
            e.ncgs = seed(3, 0);
            e.ncgsnth = seed(3, 10);
            e.bcgs = seed(3, 20);
            e.tcgs = seed(3, 30);
            e.fnu = seed(6, 40);
            e.freqarr = seed(2, 50);
            e.bin_density = seed(12, 60);
            for (index, row) in pair.iter().enumerate() {
                let step = index + 1;
                let mut fields = row.split_whitespace();
                assert_eq!(fields.next(), Some(name));
                assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), step);
                let density = [1., 2., 3.].map(|i| (100 * step) as f64 + i);
                let spectrum = |scale, count| {
                    (1..=3)
                        .flat_map(|i| (1..=count).map(move |j| (scale * step + 10 * i + j) as f64))
                        .collect()
                };
                let inputs = PlasmaInputs {
                    density: &density,
                    nonthermal_density: &density.map(|v| v + 10.),
                    field: &density.map(|v| v + 20.),
                    temperature: &density.map(|v| v + 30.),
                    bin_density: spectrum(2000, 4),
                    spectral_flux: spectrum(1000, 2),
                    frequencies: vec![(100 * step + 41) as f64, (100 * step + 42) as f64],
                };
                if legacy {
                    e.assign_historical_plasma(inputs);
                } else {
                    e.assign_plasma(inputs);
                }
                let mut actual = vec![&e.ncgs, &e.ncgsnth, &e.bcgs, &e.tcgs, &e.fnu, &e.freqarr];
                if legacy {
                    assert_eq!(e.bin_density, seed(12, 60));
                } else {
                    actual.push(&e.bin_density);
                }
                let expected: Vec<_> = fields.map(|s| s.parse::<f64>().unwrap()).collect();
                assert_eq!(
                    actual.into_iter().flatten().copied().collect::<Vec<_>>(),
                    expected,
                    "historical={legacy}, model={name}, assignment={step}"
                );
            }
        }
    }
}
