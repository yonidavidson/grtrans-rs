//! CGS plasma conversions called by the HARM-family camera models.
use grtrans_physics::{
    electron_heating::andrew_sigcut,
    fluid::{convert_fluid_vars, model},
    models::harm::scale_sim_units,
    Fluid, SourceParams,
};

#[test]
fn harm_family_converts_native_plasma_samples() {
    let mut count = 0;
    let mut nonfinite = 0;
    let mut worst = [0_f64; 6];
    for line in include_str!("../../../reference/fixtures/fortran/harm_plasma.txt").lines() {
        let mut fields = line.split_whitespace();
        let tag = fields.next().unwrap();
        let x: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
        let (group, output, expected) = match tag {
            "scale" => {
                let (n, b, t) = scale_sim_units(
                    x[0],
                    x[1],
                    x[2],
                    &[x[3] as f32],
                    &[x[4] as f32],
                    &[x[5] as f32],
                );
                (0, vec![n[0], b[0], t[0]], &x[6..])
            }
            "model" => {
                let group = x[0] as usize;
                let mut fluid = Fluid::empty();
                fluid.npts = 1;
                fluid.model = [model::HARM, model::HARM3D, model::HARMPI, model::IHARM][group - 1];
                fluid.rho = vec![x[5] as f32];
                fluid.p = vec![x[6] as f32];
                fluid.bmag = vec![x[7] as f32];
                fluid.gamma = x[8] as f32;
                fluid.kela = vec![x[9] as f32];
                fluid.kel_extra = std::array::from_fn(|i| vec![x[10 + i] as f32]);
                let source = SourceParams {
                    mbh: x[1],
                    mdot: x[2],
                    gminval: x[3],
                    sigcut: x[4],
                    jetalphaval: 0.021,
                    p1: 3.15,
                    p2: 3.72,
                    muval: 0.27,
                    ..Default::default()
                };
                let (n, nth, b, t) = convert_fluid_vars(&fluid, &source);
                (group, vec![n[0], nth[0], b[0], t[0]], &x[13..])
            }
            "cut" => {
                let i = x[0] as usize - 1;
                let field = [1., 2., 3., 4., 0., -3.][i];
                let mut rho = [1e-21, 2e-21, 3e-21, 4e-21, 0., 3e-21][i];
                let (mut temp, mut density) = (3., 2.);
                andrew_sigcut(field, &mut rho, &mut temp, &mut density, x[1]);
                (5, vec![field, rho, temp, density], &x[2..])
            }
            _ => panic!("unknown fixture record {tag}"),
        };
        assert_eq!(output.len(), expected.len());
        for (got, &want) in output.iter().zip(expected) {
            count += 1;
            if want.is_nan() {
                assert!(got.is_nan(), "{tag}: expected NaN, got {got}");
                nonfinite += 1;
            } else if want == 0.0 || want.is_infinite() {
                assert_eq!(*got, want, "{line}");
            } else {
                assert!(got.is_finite(), "{line}: {got}");
                worst[group] = worst[group].max(((got - want) / want).abs());
            }
        }
    }
    eprintln!("{count} values, {nonfinite} NaNs, largest relative error per group {worst:?}");
    assert_eq!(count, 1212);
    assert!(worst.into_iter().all(|err| err < 2e-12));
}
