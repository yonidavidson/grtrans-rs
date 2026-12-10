//! KORAL postprocessing, including independently stored nonthermal bins.
use grtrans_physics::{
    fluid::{convert_fluid_vars, model},
    Fluid, SourceParams,
};

#[test]
fn koral_masks_and_bins_match_defined_native_outputs() {
    let rows: Vec<Vec<f64>> = include_str!("../../../reference/fixtures/fortran/koral_plasma.txt")
        .lines()
        .map(|s| s.split_whitespace().map(|v| v.parse().unwrap()).collect())
        .collect();
    let mut count = 0;
    let mut worst = 0_f64;
    let (samples, remainder) = rows.as_chunks::<5>();
    assert!(remainder.is_empty());
    for points in samples {
        let row = &points[0];
        let source = SourceParams {
            nfac: row[1],
            gminval: row[2],
            sigcut: row[3],
            ..Default::default()
        };
        let models: &[i32] = match row[0] as i32 {
            0 => &[model::KORAL, model::KORAL3D, model::KORALNTH],
            1 => &[model::KORAL3D_DISK],
            2 => &[model::KORAL3D_TOPJET],
            3 => &[model::KORAL3D_BOTJET],
            other => panic!("unknown KORAL selection {other}"),
        };
        let mut fluid = Fluid::empty();
        fluid.npts = points.len();
        fluid.nrelbin = 3;
        for p in points {
            fluid.rho.push(p[4] as f32);
            fluid.p.push(p[5] as f32);
            fluid.bmag.push(p[6] as f32);
            fluid.be.push(p[7] as f32);
            fluid.nnth.extend(p[8..11].iter().map(|&v| v as f32));
        }
        for &model in models {
            fluid.model = model;
            let (density, nth, field, temp) = convert_fluid_vars(&fluid, &source);
            let bins = fluid.bin_densities_cgs();
            for (i, p) in points.iter().enumerate() {
                let output = [
                    density[i],
                    nth[i],
                    field[i],
                    temp[i],
                    bins[3 * i],
                    bins[3 * i + 1],
                    bins[3 * i + 2],
                ];
                assert_eq!(p[11..].len(), output.len());
                for (got, &want) in output.into_iter().zip(&p[11..]) {
                    count += 1;
                    assert!(got.is_finite());
                    if want == 0. {
                        assert_eq!(got, want);
                    } else {
                        worst = worst.max(((got - want) / want).abs());
                    }
                }
            }
        }
    }
    assert_eq!(count, 1260);
    eprintln!("{count} values across six selectors; largest relative difference {worst:e}");
    assert!(worst < 2e-12);
}
