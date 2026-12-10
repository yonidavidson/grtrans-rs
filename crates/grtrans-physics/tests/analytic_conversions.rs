//! Defined outputs of the nine native converters for analytic fluid models.
use grtrans_physics::fluid::{convert_fluid_vars, model, Fluid, SourceParams};

#[test]
fn analytic_model_conversions_match_the_native_assignments() {
    let mut f = Fluid::empty();
    f.npts = 12;
    for j in 1..=12 {
        f.rho.push((j as f32 - 3.) / 4.);
        f.rho2.push((j * j + 3) as f32 / 16.);
        f.p.push((1 << j) as f32 / 8.);
        f.bmag.push((j as f32 - 4.) / 2.);
    }
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/analytic_conversions.txt").lines();
    let mut compared = 0;
    let mut exact = 0;
    for config in 1..=3 {
        let source = SourceParams {
            nfac: 0.25 * config as f64,
            bfac: 3.5 - config as f64,
            muval: 1. / (config + 1) as f64,
            gminval: (1 + (config - 1) * 7) as f64,
            ..Default::default()
        };
        for (m, id) in [
            model::FFJET,
            model::THINDISK,
            model::NUMDISK,
            model::SPHACC,
            model::SARIAF,
            model::HOTSPOT,
            model::SCHNITTMAN,
            model::TOY,
            model::POWERLAW,
        ]
        .into_iter()
        .enumerate()
        {
            f.model = id;
            let (ncgs, nonthermal, field, temp) = convert_fluid_vars(&f, &source);
            for j in 0..f.npts {
                let mut row = lines.next().unwrap().split_whitespace();
                for index in [config, m + 1, j + 1] {
                    assert_eq!(row.next().unwrap().parse::<usize>().unwrap(), index);
                }
                let mask = row.next().unwrap().parse::<u32>().unwrap();
                for (column, value) in [ncgs[j], nonthermal[j], field[j], temp[j]]
                    .into_iter()
                    .enumerate()
                {
                    let expected = row.next().unwrap().parse::<f64>().unwrap();
                    // Fortran INTENT(OUT) fields omitted by that converter have no defined value.
                    if mask & (1 << column) != 0 {
                        assert!(
                            (value - expected).abs() <= 1e-13 * expected.abs(),
                            "model {id}, sample {j}, field {column}: {value:e} vs {expected:e}"
                        );
                        compared += 1;
                        exact += usize::from(value == expected);
                    }
                }
                assert!(row.next().is_none());
            }
        }
    }
    assert!(lines.next().is_none());
    println!("{exact} of {compared} defined values matched exactly");
    assert_eq!(compared, 1008);
}
