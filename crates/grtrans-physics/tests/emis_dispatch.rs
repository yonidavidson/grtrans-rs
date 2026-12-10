//! Per-call dispatch results from every named emission model at c76cb11.
use grtrans_physics::{
    binned::GammaBins,
    emissivity::{calc_emissivity, lambda, polsynchemis_wrapper, Emis, EmisParams},
};

const DATA: &str = include_str!("../../../reference/fixtures/fortran/emis_dispatch.txt");

#[test]
fn all_named_emission_models() {
    let mut lines = DATA.lines();
    let density = [1e6, 3e6, 5e6];
    let temp = [8e10, 2e11, 3e11];
    let angle = [0.3, 0.9, 1.2];
    let mut nmodels = 0;
    let mut compared = 0;
    let mut worst = 0_f64;
    while let Some(line) = lines.next() {
        let mut header = line.split_whitespace();
        assert_eq!(header.next(), Some("model"));
        let name = header.next().unwrap();
        let mut e = Emis::select(name);
        for actual in [e.type_, e.neq as i32, e.nk as i32] {
            assert_eq!(actual, header.next().unwrap().parse::<i32>().unwrap());
        }
        e.initialize(3, &[0.5, 0.875, 1.3], &angle, &[0.2, 0.5, 0.8]);
        for actual in &e.incang {
            assert_eq!(*actual, header.next().unwrap().parse::<f64>().unwrap());
        }
        assert!(header.next().is_none());
        e.assign_params(&temp);
        e.assign_synch_params(&density, &density.map(|n| 0.12 * n), &[5., 20., 40.], &temp);
        e.set_synchpl_model(3., &[3., 4., 5.], 1e5);
        if matches!(name, "BINS" | "HYBRIDTHBINS") {
            e.electron_bins = Some(GammaBins::new(1.25, 2048., 4).unwrap());
            e.bin_density = density
                .into_iter()
                .flat_map(|n| [0.1, 0.2, 0.03, 0.004].map(|x| x * n))
                .collect();
        }
        if name.starts_with("INTERP") {
            e.fnu = (1..=3)
                .flat_map(|i| [1., 2., 6.].map(|x| x * f64::from(i)))
                .collect();
            e.freqarr = vec![1e10, 1e11, 1e12];
        }
        e.kcoef.fill(-31.);
        let mut compare = |label: &str, e: &Emis| {
            for (j, kcoef) in e.j.chunks_exact(e.neq).zip(e.kcoef.chunks_exact(e.nk)) {
                let mut fields = lines.next().unwrap().split_whitespace();
                assert_eq!(fields.next(), Some(label));
                let count = if label == "sample" && name.starts_with("INTERP") {
                    1
                } else {
                    e.neq + e.nk
                };
                for &v in j.iter().chain(kcoef).take(count) {
                    let expected: f64 = fields.next().unwrap().parse().unwrap();
                    let err = if expected == 0. {
                        assert_eq!(v, 0., "{name} {label}: expected a zero coefficient");
                        0.
                    } else {
                        ((v - expected) / expected).abs()
                    };
                    assert!(
                        err < 5e-7,
                        "{name} {label}: {v:e} vs {expected:e} (error {err:e})"
                    );
                    worst = worst.max(err);
                    compared += 1;
                }
                assert!(fields.next().is_none());
            }
        };
        for (i, mask) in [
            [true, false, true, false, true, false, true],
            [false; 7],
            [true; 7],
        ]
        .into_iter()
        .enumerate()
        {
            let k = (i + 1) as f64;
            let otherargs = if name == "MAXCOMP" {
                vec![2., k, 0.2, 0.5, 0.3]
            } else {
                vec![2., 0.2, 0.5, 0.3]
            };
            let ep = EmisParams {
                coefficient_mask: Some(mask),
                otherargs: Some(otherargs),
                ..Default::default()
            };
            calc_emissivity(&[2e10 * k, 1e11 * k, 3e11 * k], &mut e, &ep);
            assert!(e.otherargs.is_empty());
            compare("sample", &e);
        }
        if matches!(
            name,
            "POLSYNCHTH" | "SYNCHPL" | "POLSYNCHPL" | "HYBRIDTH" | "HYBRIDPL" | "HYBRIDTHPL"
        ) {
            e.kcoef.fill(-37.);
            polsynchemis_wrapper(&[6e10, 3e11, 9e11], &mut e).unwrap();
            compare("synchrotron", &e);
        } else {
            assert!(polsynchemis_wrapper(&[6e10, 3e11, 9e11], &mut e).is_err());
        }
        lambda(&mut e);
        compare("lambda", &e);
        nmodels += 1;
    }
    assert_eq!((nmodels, compared), (22, 1680));
    eprintln!("{nmodels} models, {compared} coefficients, maximum error {worst:e}");
}
