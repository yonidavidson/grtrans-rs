use grtrans_physics::{binned::synchrotron_kernels, polsynch::*};

#[test]
fn thermal_power_law_and_bin_fits_match_the_original_bodies() {
    let mut maxima = [0f64; 5];
    let mut exact = [0usize; 5];
    let mut counts = [0usize; 5];
    let mut check = |got: f64, want: f64, group: usize, arg: f64| {
        if got == want {
            exact[group] += 1;
        } else {
            assert!(
                got.is_finite() && want.is_finite(),
                "{arg}: {got} vs {want}"
            );
            let error = if want == 0. {
                got.abs()
            } else {
                (got - want).abs() / want.abs()
            };
            maxima[group] = maxima[group].max(error);
        }
        counts[group] += 1;
    };
    let t = tables().view();
    for line in include_str!("../../../reference/fixtures/fortran/synchrotron_fits.txt").lines() {
        let (kind, words) = line.split_once(' ').unwrap();
        let row: Vec<f64> = words
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        if kind == "fit" {
            let x = row[0];
            let (fx, k53) = synchrotron_kernels(x);
            let values = [
                shffunc(x),
                jffunc(x),
                shgmfunc(x),
                iqx(x),
                ivx(x),
                iix(x),
                shffunc(x),
                jffunc(x),
                shgmfunc(x),
                ipx(x),
                fx,
                k53,
            ];
            assert_eq!(row.len(), values.len() + 1);
            for (i, (got, &want)) in values.into_iter().zip(&row[1..]).enumerate() {
                check(got, want, usize::from(i >= 10), x);
            }
        } else if kind == "rotation" {
            let [nu, n, b, t, theta]: [f64; 5] = row[..5].try_into().unwrap();
            let groups = [
                polsynchth(&[nu], &[n], &[b], &[t], &[theta]),
                sympolemisth(&[nu], &[n], &[b], &[t], &[theta]),
            ];
            assert_eq!(row.len(), 27);
            for (result, want) in groups.iter().zip(row[5..].as_chunks::<11>().0.iter()) {
                for (j, (&v, &expected)) in result[0].iter().zip(want).enumerate() {
                    if j == 10 {
                        assert_eq!(v.signum(), expected.signum());
                    }
                    check(v, expected, 3 + usize::from(j == 10), nu);
                }
            }
        } else {
            assert_eq!(kind, "power");
            let [min, max, p] = [row[0], row[1], row[2]];
            let (g, gp, gv, ga, gap, gav) = get_polsynchpl_facs(&[min], &[max], &[p]);
            let (unpol, abs) = get_synchpl_facs(&t, min, max, p);
            let values = [g[0], gp[0], gv[0], ga[0], gap[0], gav[0], unpol, abs];
            assert_eq!(row.len(), values.len() + 3);
            for (got, &want) in values.into_iter().zip(&row[3..]) {
                check(got, want, 2, min);
            }
        }
    }
    eprintln!("thermal, binned and power-law fit comparisons {exact:?}/{counts:?} exact, maximum errors {maxima:?}");
    assert_eq!(counts, [410, 82, 192, 320, 32]);
    assert!(maxima[..4].iter().all(|&v| v < 2e-12) && maxima[4] < 5e-8);
}
