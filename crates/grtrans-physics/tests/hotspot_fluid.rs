use grtrans_core::FourVector;
use grtrans_physics::fluid::{
    get_fluid_vars, initialize_fluid_model, try_load_fluid_model, FluidArgs, ModelState,
};
use grtrans_physics::models::hotspot::hotspot_vals;
use grtrans_physics::models::schnittman::schnittman_hotspot_vals;

#[test]
fn two_orbiting_hotspots_match_sampled_fortran_fluid_states() {
    let mut lines = include_str!("../../../reference/fixtures/fortran/hotspot_fluid.txt").lines();
    let mut counts = [0; 2];
    let mut exact = [0; 2];
    let mut maxima = [[0f64; 3]; 2];
    for config in 1..=3 {
        let mut models = Vec::new();
        for stage in 0..4 {
            let mut h = lines.next().unwrap().split_whitespace();
            assert_eq!(h.next(), Some("state"));
            assert_eq!(h.next().unwrap().parse::<i32>().unwrap(), config);
            assert_eq!(h.next().unwrap().parse::<usize>().unwrap(), stage);
            let [a, rs, r0, n0, time, dt] =
                std::array::from_fn(|_| h.next().unwrap().parse::<f64>().unwrap());
            if stage == 0 {
                let args = FluidArgs {
                    rspot: rs,
                    r0spot: r0,
                    n0spot: n0,
                    bl06: config - 2,
                    ..Default::default()
                };
                for name in ["SCHNITTMAN", "HOTSPOT"] {
                    models.push(try_load_fluid_model(name, a, &args).unwrap());
                }
            }
            for (m, model) in models.iter_mut().enumerate() {
                let mut ray = Vec::new();
                let mut expected = Vec::new();
                for _ in 0..12 {
                    let mut f = lines.next().unwrap().split_whitespace();
                    assert_eq!(f.next(), Some(if m == 0 { "spot1" } else { "spot2" }));
                    let position = std::array::from_fn(|_| f.next().unwrap().parse().unwrap());
                    ray.push(FourVector::flat(position));
                    expected.push(f.map(|w| w.parse::<f64>().unwrap()).collect::<Vec<_>>());
                }
                let direct = match &mut model.state {
                    ModelState::Schnittman(spot) => {
                        spot.advance(dt as f32);
                        assert_eq!(
                            [spot.rspot, spot.r0spot, spot.n0spot, spot.tspot],
                            [rs, r0, n0, time]
                        );
                        Some(schnittman_hotspot_vals(spot, &ray, a))
                    }
                    ModelState::Hotspot(spot) => {
                        spot.advance(dt as f32);
                        assert_eq!(spot.tspot, -time);
                        None
                    }
                    _ => unreachable!(),
                };
                let mut f = initialize_fluid_model(model, ray.len());
                let k = vec![FourVector::flat([1., 0.015, -0.01, 0.03]); ray.len()];
                let local = match &model.state {
                    ModelState::Hotspot(spot) => Some(hotspot_vals(spot, &ray, &k, a).3),
                    _ => None,
                };
                get_fluid_vars(model, &ray, &k, a, &mut f);
                for (i, row) in expected.iter().enumerate() {
                    if let Some(ref direct) = direct {
                        assert_eq!(direct[i] as f32, f.rho[i]);
                    }
                    let actual = [f64::from(f.rho[i]), f64::from(f.bmag[i])]
                        .into_iter()
                        .chain(f.u[i].data)
                        .chain(f.b[i].data)
                        .chain(f.u[i].metric.0)
                        .chain(local.iter().flat_map(|coords| coords[i].data));
                    assert_eq!(row.len(), if m == 0 { 20 } else { 24 });
                    if let Some(ref coords) = local {
                        assert_eq!(coords[i].metric, f.u[i].metric);
                    }
                    assert_eq!(f.b[i].metric, f.u[i].metric);
                    for (j, (v, &r)) in actual.zip(row).enumerate() {
                        let group = usize::from(j >= 2) + usize::from(j >= 10);
                        let error = (v - r).abs() / r.abs().max(1.);
                        assert!(error.is_finite(), "{config} {m} {stage} {i} {j}: {v} {r}");
                        maxima[m][group] = maxima[m][group].max(error);
                        counts[m] += 1;
                        exact[m] += usize::from(v == r);
                    }
                }
            }
        }
    }
    assert!(lines.next().is_none());
    eprintln!("Schnittman, BL hotspot: {exact:?}/{counts:?} exact, scaled fluid, vectors and metric errors {maxima:?}");
    assert_eq!(counts, [2880, 3456]);
    assert!(maxima.into_iter().flatten().all(|e| e < 2e-6));
}
