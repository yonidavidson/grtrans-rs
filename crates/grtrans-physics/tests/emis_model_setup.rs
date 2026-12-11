//! Model configuration and the public no-op helpers in both original modules.
use grtrans_physics::{binned::GammaBins, Emis};

#[test]
fn repeated_configuration_matches_the_two_fortran_dispatchers() {
    let active = include_str!("../../../reference/fixtures/fortran/emis_model_setup.txt");
    let historical = include_str!("../../../reference/fixtures/fortran/emis_model_setup_old.txt");
    let mut compared = 0;
    let mut exact = 0;
    let mut worst = 0_f64;
    for (legacy, data, models) in [(false, active, 22), (true, historical, 12)] {
        let rows: Vec<_> = data.lines().collect();
        let mut model_count = 0;
        for group in
            rows.chunk_by(|a, b| a.split_once(' ').unwrap().0 == b.split_once(' ').unwrap().0)
        {
            let name = group[0].split_once(' ').unwrap().0;
            let mut e = Emis::select(name);
            e.initialize(3, &[1.; 3], &[1.; 3], &[1.; 3]);
            e.tcgs = vec![128., 256., 384.];
            e.p = vec![-1., -2., -3.];
            e.gmin = vec![-11., -12., -13.];
            e.gmax = -8.;
            e.freqarr = vec![101., 102., 103.];
            e.fnu = vec![401., 402., 403.];
            e.j.fill(-17.);
            e.kcoef.fill(11.);
            e.electron_bins =
                Some(GammaBins::from_centers_and_widths(&[-1., -4.], &[-2., -8.]).unwrap());
            for line in group {
                let mut fields = line.split_whitespace();
                assert_eq!(fields.next(), Some(name));
                let step: f32 = fields.next().unwrap().parse().unwrap();
                let stage = fields.next().unwrap();
                let gmin = [1., 2., 3.].map(|i| f64::from(i + step / 7.));
                let index = f64::from(2.73 * step);
                let gmax = f64::from(481.3 * step);
                // The interp, lambda and active thermal lines come from calls
                // to those named helpers after the original generic dispatch.
                if legacy {
                    e.configure_historical_model(
                        index,
                        &gmin,
                        gmax,
                        &[0.5 * step, 0.25 * step, 0.125 * step],
                    );
                } else {
                    let grid =
                        GammaBins::new(f64::from(2. * step), f64::from(32. * step), 2).unwrap();
                    e.configure_model(index, &gmin, gmax, Some(grid)).unwrap();
                }
                let mut actual = e.tcgs.clone();
                actual.extend(&e.p);
                actual.extend(&e.gmin);
                actual.push(e.gmax);
                actual.extend(&e.freqarr);
                actual.extend(&e.fnu);
                actual.push(e.j.iter().sum());
                actual.push(e.kcoef.iter().sum());
                assert!(e.j.iter().all(|&v| v == -17.));
                assert!(e.kcoef.iter().all(|&v| v == 11.));
                if !legacy {
                    let bins = e.electron_bins.as_ref().unwrap().centers_and_widths();
                    actual.extend(bins.iter().map(|b| b.0));
                    actual.extend(bins.iter().map(|b| b.1));
                }
                for value in actual {
                    let reference: f64 = fields.next().unwrap().parse().unwrap();
                    let rel = (value - reference).abs() / reference.abs().max(1.);
                    assert!(rel < 2e-14, "{name} {step} {stage}: {value} vs {reference}");
                    worst = worst.max(rel);
                    exact += usize::from(value == reference);
                    compared += 1;
                }
                assert!(fields.next().is_none());
            }
            model_count += 1;
        }
        assert_eq!(model_count, models);
    }
    assert_eq!(compared, 1684);
    eprintln!("{exact}/{compared} configuration values exact, maximum scaled difference {worst:e}");
}

#[test]
fn binned_models_require_a_grid_and_can_reuse_it() {
    for name in ["BINS", "HYBRIDTHBINS"] {
        let mut e = Emis::select(name);
        assert!(e.configure_model(0., &[], 0., None).is_err());
        e.configure_model(0., &[], 0., Some(GammaBins::new(2., 8., 3).unwrap()))
            .unwrap();
        let bins = e
            .electron_bins
            .as_ref()
            .unwrap()
            .centers_and_widths()
            .to_vec();
        let empty = GammaBins::from_centers_and_widths(&[], &[]).unwrap();
        assert!(e.configure_model(0., &[], 0., Some(empty)).is_err());
        e.configure_model(0., &[], 0., None).unwrap();
        assert_eq!(e.electron_bins.unwrap().centers_and_widths(), bins);
    }
}
