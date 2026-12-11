//! Allocation sizes and retained ray data in the two native emissivity modules.
use grtrans_physics::{binned::GammaBins, Emis, PlasmaInputs};

fn dimensions(e: &Emis, legacy: bool) -> Vec<usize> {
    let mut result = vec![
        e.npts,
        e.nfreq,
        e.neq,
        e.nk,
        e.j.len(),
        e.kcoef.len(),
        e.rshift.len(),
        e.gmin.len(),
        e.incang.len(),
        e.cosne.len(),
        e.ncgs.len(),
        e.ncgsnth.len(),
        e.bcgs.len(),
        e.tcgs.len(),
        e.p.len(),
        e.fnu.len(),
        e.freqarr.len(),
    ];
    if !legacy {
        let bins = e
            .electron_bins
            .as_ref()
            .map_or(0, |g| g.centers_and_widths().len());
        result.extend([e.bin_density.len(), bins, bins]);
    }
    result
}

fn check_sizes(line: &str, model: &str, case: usize, stage: &str, e: &Emis, legacy: bool) {
    let mut fields = line.split_whitespace();
    assert_eq!(fields.next(), Some(model));
    assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), case);
    assert_eq!(fields.next(), Some(stage));
    let expected: Vec<usize> = fields.map(|v| v.parse().unwrap()).collect();
    assert_eq!(dimensions(e, legacy), expected, "{model} {case} {stage}");
}

fn compare(line: &str, tag: &str, values: &[f64]) {
    let mut fields = line.split_whitespace();
    assert_eq!(fields.next(), Some(tag));
    for &value in values {
        let reference: f64 = fields.next().unwrap().parse().unwrap();
        assert!((value - reference).abs() <= 2e-14 * reference.abs().max(1.));
    }
    assert!(fields.next().is_none());
}

#[test]
fn ray_storage_matches_both_fortran_modules() {
    for (legacy, fixture, models) in [
        (
            false,
            include_str!("../../../reference/fixtures/fortran/emis_storage.txt"),
            22,
        ),
        (
            true,
            include_str!("../../../reference/fixtures/fortran/emis_storage_old.txt"),
            12,
        ),
    ] {
        let mut lines = fixture.lines();
        for _ in 0..models {
            for (idx, (n, nf, nb)) in [(3, 2, 4), (1, 4, 2), (0, 2, 1)].into_iter().enumerate() {
                let init = lines.next().unwrap();
                let name = init.split_whitespace().next().unwrap();
                let mut e = Emis::select(name);
                let v: Vec<_> = (1..=n).map(|i| i as f64).collect();
                let scale = |x: f64| v.iter().map(|i| i * x).collect::<Vec<_>>();
                let grid = GammaBins::new(2., 32., nb).unwrap();
                e.initialize_with_tables(&v, &scale(2.), &scale(3.), nf, Some(grid))
                    .unwrap();
                check_sizes(init, name, idx + 1, "init", &e, legacy);
                assert!(e.j.iter().chain(&e.kcoef).all(|&x| x == 0.));
                let frame: Vec<_> = e
                    .rshift
                    .iter()
                    .chain(&e.incang)
                    .chain(&e.cosne)
                    .copied()
                    .collect();
                compare(lines.next().unwrap(), "frame", &frame);
                let inputs = PlasmaInputs {
                    density: &v,
                    nonthermal_density: &scale(5.),
                    field: &scale(3.),
                    temperature: &scale(4.),
                    frequencies: (1..=nf).map(|j| (40 + j) as f64).collect(),
                    spectral_flux: vec![1.; n * nf],
                    bin_density: vec![2.; n * nb],
                };
                if legacy {
                    e.assign_historical_plasma(inputs);
                } else {
                    e.assign_plasma(inputs);
                }
                e.release();
                check_sizes(lines.next().unwrap(), name, idx + 1, "released", &e, legacy);
                let mut kept = e.incang.clone();
                kept.extend(&e.freqarr);
                kept.extend(&e.ncgsnth);
                if let Some(bins) = e.electron_bins.as_ref() {
                    kept.extend(bins.centers_and_widths().iter().map(|b| b.0));
                    kept.extend(bins.centers_and_widths().iter().map(|b| b.1));
                }
                compare(lines.next().unwrap(), "kept", &kept);
            }
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn invalid_dimensions_preserve_an_existing_ray() {
    let mut e = Emis::select("BINS");
    e.initialize_with_tables(
        &[1.],
        &[2.],
        &[3.],
        2,
        Some(GammaBins::new(2., 32., 3).unwrap()),
    )
    .unwrap();
    e.bin_density.fill(4.);
    assert!(e
        .initialize_with_tables(&[1., 2.], &[2.], &[3.], 1, None)
        .is_err());
    assert!(e.initialize_with_tables(&[], &[], &[], 0, None).is_err());
    assert_eq!(e.npts, 1);
    assert_eq!(e.bin_density, [4.; 3]);
    assert_eq!(e.incang, [2.]);
}
