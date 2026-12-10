use grtrans_core::four_vector::{FourVector, Metric};
use grtrans_physics::fluid::{
    get_fluid_vars, get_fluid_vars_single, initialize_fluid_model, try_load_fluid_model, FluidArgs,
    ModelState,
};
use grtrans_physics::models::{powerlaw, sariaf, sphacc, thindisk, toy};

#[test]
fn analytic_fluid_samples_and_geometric_fields_match_grtrans() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/analytic_fluid_dispatch.txt").lines();
    let mut cases = 0;
    let mut worst = [0f64; 5];
    while let Some(line) = lines.next() {
        let mut header = line.split_whitespace();
        let name = header.next().unwrap();
        let model: i32 = header.next().unwrap().parse().unwrap();
        let spin: f64 = header.next().unwrap().parse().unwrap();
        let args = FluidArgs {
            nscl: 2.75e6,
            tscl: if name == "TOY" { 0.8 } else { 1.125e11 },
            nnthscl: 7.25e4,
            nnthp: 2.9,
            beta: 1.25,
            np: -0.125,
            tp: 0.375,
            rin: 3.5,
            rout: 80.,
            thin: -1.25,
            thout: 1.25,
            phiin: 0.15,
            phiout: 2.25,
            mbh: 10.,
            mdot: 0.1,
            bl06: i32::from(spin != 0.),
            ..Default::default()
        };
        let mut loaded = try_load_fluid_model(name, spin, &args).unwrap();
        let rows: Vec<Vec<f64>> = lines
            .by_ref()
            .take(6)
            .map(|r| r.split_whitespace().map(|v| v.parse().unwrap()).collect())
            .collect();
        let x: Vec<_> = rows
            .iter()
            .map(|r| FourVector {
                data: r[..4].try_into().unwrap(),
                metric: Metric([0.; 10]),
            })
            .collect();
        let k: Vec<_> = (1..=6)
            .map(|i| FourVector {
                data: [1.5, 0.3, 0.01 * f64::from(i), -0.032],
                metric: Metric([0.; 10]),
            })
            .collect();
        for standalone in [false, true] {
            let mut f = initialize_fluid_model(&loaded, 6);
            assert_eq!(f.model, model);
            f.rho.fill(-89.);
            for u in &mut f.u {
                u.data = [1., 0., 0., 0.1];
                u.metric = Metric([37.; 10]);
            }
            for b in &mut f.b {
                b.data = [0.; 4];
                b.metric = Metric([37.; 10]);
            }
            get_fluid_vars_single(&x[0], &k[0], spin, &mut f);
            assert_eq!(f.rho, [-89.; 6]);
            if standalone {
                match &mut loaded.state {
                    ModelState::Thindisk(s) => {
                        thindisk::get_thindisk_fluidvars(s, &x, &k, spin as f32, &mut f)
                    }
                    ModelState::Powerlaw(s) => {
                        powerlaw::get_powerlaw_fluidvars(s, &x, spin as f32, &mut f)
                    }
                    ModelState::Sariaf(s) => {
                        sariaf::get_sariaf_fluidvars(s, &x, spin as f32, &mut f)
                    }
                    ModelState::Toy(s) => toy::get_toy_fluidvars(s, &x, spin, &mut f),
                    ModelState::Sphacc => sphacc::get_sphacc_fluidvars(&x, &mut f),
                    _ => panic!("unexpected model"),
                }
            } else {
                get_fluid_vars(&mut loaded, &x, &k, spin, &mut f);
            }
            for (i, row) in rows.iter().enumerate() {
                let mut actual = [0f64; 32];
                actual[0] = f64::from(f.rho[i]);
                if matches!(name, "POWERLAW" | "SARIAF" | "SPHACC") {
                    actual[1] = f64::from(f.p[i]);
                }
                if name != "THINDISK" {
                    actual[2] = f64::from(f.bmag[i]);
                }
                if matches!(name, "POWERLAW" | "SARIAF") {
                    actual[3] = f64::from(f.rho2[i]);
                }
                actual[4..8].copy_from_slice(&f.u[i].data);
                if name != "TOY" {
                    actual[8..12].copy_from_slice(&f.b[i].data);
                }
                actual[12..22].copy_from_slice(&f.u[i].metric.0);
                actual[22..].copy_from_slice(&f.b[i].metric.0);
                assert_eq!(row.len(), 36);
                for (field, (a, &r)) in actual.into_iter().zip(&row[4..]).enumerate() {
                    let err = (a - r).abs() / r.abs().max(1.);
                    worst[cases % 5] = worst[cases % 5].max(err);
                    assert!(
                        err < 2e-6,
                        "{name}, spin {spin}, point {i}, field {field}: {a:e} vs {r:e}"
                    );
                }
            }
        }
        cases += 1;
    }
    assert_eq!(cases, 15);
    println!("Maximum scaled differences for THINDISK, POWERLAW, SARIAF, TOY, SPHACC {worst:?}");
}

#[test]
fn spherical_accretion_uses_native_precision_for_the_field_four_vector() {
    let radii = [3.125, 5.75, 8.125, 12.77, 39.8, 83.5];
    let x = radii.map(|r| FourVector::flat([0., r, 1., 0.]));
    let loaded = try_load_fluid_model("SPHACC", 0., &FluidArgs::default()).unwrap();
    let mut f = initialize_fluid_model(&loaded, x.len());
    sphacc::get_sphacc_fluidvars(&x, &mut f);
    let inverse = radii.map(|r| (1.0 / r) as f32);
    let (density, field, temp, ur) = sphacc::sphacc_vals(&inverse);
    assert_eq!(f.rho, density);
    assert_eq!(f.p, temp);
    for i in 0..x.len() {
        let tt = f64::from(-(1. - 2. * inverse[i]));
        let rr = (-1. / tt) as f32;
        let radial = f64::from(ur[i]);
        let square = field[i] * field[i];
        let time = f.u[i].data[0];
        let bt = (radial * radial * f64::from(rr) * f64::from(square)
            / (radial * radial * tt * f64::from(rr) + time * time * tt * tt))
            .sqrt();
        let br = -(f64::from(square / rr) - bt * bt * tt / f64::from(rr)).sqrt();
        assert_eq!(f.b[i].data, [bt, br, 0., 0.]);
    }
}
