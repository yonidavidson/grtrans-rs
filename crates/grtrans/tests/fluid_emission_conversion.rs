use grtrans::driver::convert_model;
use grtrans_physics::{
    emissivity::Emis,
    fluid::{convert_fluid_vars, model, Fluid, SourceParams},
};

#[test]
fn convert_model_populates_emissivity_and_source_arrays() {
    let mut f = Fluid::empty();
    f.npts = 4;
    f.nfreq = 3;
    f.rho = vec![1e6, 3.1e6, 5.5e6, 1e8];
    f.rho2 = vec![2e5, 4e5, 8e5, 3e6];
    f.p = vec![1e8, 3e10, 8e11, 3e12];
    f.bmag = vec![0.7, 13.33, 33., 100.];
    f.freq_tab = vec![3.11e9, 1.33e10, 2.45e11];
    f.fnu = (1..=4)
        .flat_map(|i| [1.1e-11f32, 2.7e-9, 8.11e-10].map(|v| v * i as f32))
        .collect();
    let mut sp = SourceParams {
        muval: 0.25,
        jetalphaval: 0.03,
        gminval: 3.125,
        p2: 3.,
        gmax: 31.,
        nfac: 2.7,
        bfac: 0.375,
        ..Default::default()
    };
    let fixture = include_str!("../../../reference/fixtures/fortran/fluid_emission_conversion.txt");
    let mut lines = fixture.lines();
    let mut max_rel = 0f64;
    let mut cases = 0;
    while let Some(line) = lines.next() {
        let fields: Vec<_> = line.split_whitespace().collect();
        let name = fields[0];
        sp.type_ = SourceParams::source_type(fields[1]).unwrap();
        assert_eq!(sp.type_, fields[2].parse().unwrap());
        f.model = match name {
            "HYBRIDTHPL" => model::POWERLAW,
            "POLSYNCHPL" => model::SARIAF,
            "SYNCHPL" => model::FFJET,
            "INTERP" => model::PHATDISK,
            _ => panic!("unexpected reference model"),
        };
        let mut e = Emis::select(name);
        e.initialize(4, &[1.; 4], &[0.5; 4], &[0.; 4]);
        sp.initialize_points(f.npts);
        assert_eq!((sp.mu.len(), sp.jetalpha.len(), sp.gmin.len()), (4, 4, 4));
        convert_model(&f, &mut sp, &mut e).unwrap();
        for i in 0..4 {
            let mut actual = vec![sp.gmin[i], sp.mu[i], sp.jetalpha[i]];
            if name == "INTERP" {
                actual.extend_from_slice(&e.freqarr);
                actual.extend_from_slice(&e.fnu[3 * i..3 * i + 3]);
            } else {
                actual.extend([e.ncgs[i], e.ncgsnth[i], e.bcgs[i], e.tcgs[i]]);
            }
            let reference: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(reference.len(), actual.len());
            for (a, r) in actual.into_iter().zip(reference) {
                if r == 0. {
                    assert_eq!(a, 0.);
                } else {
                    let rel = ((a - r) / r).abs();
                    max_rel = max_rel.max(rel);
                    assert!(rel < 5e-13, "{line}, point {i}: {a:e} vs {r:e}");
                }
            }
        }
        let (density, mut nonthermal, field, temperature) = convert_fluid_vars(&f, &sp);
        sp.assign_plasma(&density, &temperature, &mut nonthermal);
        for i in 0..4 {
            let inputs = [density[i], nonthermal[i], field[i], temperature[i]];
            let expected: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!(expected.len(), 4);
            for (v, r) in inputs.into_iter().zip(expected) {
                assert!((v - r).abs() <= 5e-13 * r.abs());
            }
        }
        if name == "INTERP" {
            let (flux, freq) = f.phatdisk_spectrum();
            for row in flux.as_chunks::<3>().0 {
                let expected: Vec<f64> = lines
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!([freq.as_slice(), row].concat(), expected);
            }
        }
        sp.release_points();
        assert!(sp.mu.is_empty() && sp.jetalpha.is_empty() && sp.gmin.is_empty());
        assert_eq!(sp.jetalphaval, 0.03);
        cases += 1;
    }
    assert_eq!(cases, 6);
    println!("Maximum relative fluid-to-emissivity error {max_rel:e}");
}
