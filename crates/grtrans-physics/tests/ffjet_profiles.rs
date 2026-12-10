//! Native square-grid reader and local vector comparison from
//! reference/upstream/ffjet_profiles.f90.
use grtrans_core::four_vector::FourVector;
use grtrans_physics::models::ffjet::{ffjet_vals, read_ffjet, FfjetData};
use std::path::Path;

const REFERENCE: &str = include_str!("../../../reference/fixtures/fortran/ffjet_profiles.txt");

#[test]
fn allocation_and_release_track_the_native_optional_arrays() {
    for (auxiliary, azimuth) in [(false, false), (true, true), (true, false), (false, true)] {
        let mut grid = FfjetData::allocate(7, 11, auxiliary, azimuth);
        assert_eq!((grid.rc_arr.len(), grid.thc_arr.len()), (7, 7));
        assert_eq!(
            (grid.rho_arr.len(), grid.p_arr.len(), grid.bph_arr.len()),
            (11, 11, 11)
        );
        assert_eq!(grid.phc_arr.as_ref().map(Vec::len), azimuth.then_some(7));
        assert_eq!(
            grid.aux1_arr.as_ref().map(Vec::len),
            auxiliary.then_some(11)
        );
        assert_eq!(
            grid.aux2_arr.as_ref().map(Vec::len),
            auxiliary.then_some(11)
        );
        grid.release();
        assert_eq!((grid.rc_arr.capacity(), grid.bph_arr.capacity()), (0, 0));
        assert!(grid.phc_arr.is_none() && grid.aux1_arr.is_none() && grid.aux2_arr.is_none());
    }
}

#[test]
fn reads_both_native_formats_and_samples_the_two_vector_metrics() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures/fortran");
    for file in ["ffjet_little.dat", "ffjet_big_split.dat"] {
        let mut grid = read_ffjet(&root.join(file)).unwrap();
        assert_eq!((grid.nx1, grid.nx2), (5, 5));
        assert!(grid.phc_arr.is_none());
        assert_eq!(grid.p_arr, vec![0.; 25]);
        let mut sampled = 0;
        let mut read_cells = 0;
        let mut worst = 0_f64;
        for line in REFERENCE.lines() {
            let mut fields = line.split_whitespace();
            let tag = fields.next().unwrap();
            if tag == "C" {
                let i = fields.next().unwrap().parse::<usize>().unwrap() - 1;
                let expected: Vec<f32> = fields.map(|x| x.parse().unwrap()).collect();
                let columns = [
                    &grid.rc_arr,
                    &grid.thc_arr,
                    &grid.rho_arr,
                    &grid.b0_arr,
                    &grid.br_arr,
                    &grid.bth_arr,
                    &grid.bph_arr,
                    &grid.u0_arr,
                    &grid.vr_arr,
                    &grid.vth_arr,
                    &grid.vph_arr,
                    grid.aux1_arr.as_ref().unwrap(),
                    grid.aux2_arr.as_ref().unwrap(),
                ];
                assert_eq!(columns.map(|col| col[i]).as_slice(), expected);
                grid.p_arr[i] = (i + 1) as f32 / 8.;
                read_cells += 1;
            } else {
                assert_eq!(tag, "P");
                let config = fields.next().unwrap().parse::<usize>().unwrap();
                let index = fields.next().unwrap();
                let r = fields.next().unwrap().parse().unwrap();
                let theta = fields.next().unwrap().parse().unwrap();
                let x = FourVector::flat([0., r, theta, 0.]);
                let (rho, p, mag, u, b) = ffjet_vals(&grid, &[x], (config as f32 - 2.) * 0.875);
                assert_eq!(u[0].metric.0, b[0].metric.0);
                let actual = [f64::from(rho[0]), f64::from(p[0]), f64::from(mag[0])]
                    .into_iter()
                    .chain(b[0].data)
                    .chain(u[0].data)
                    .chain(b[0].metric.0)
                    .chain(u[0].metric.0);
                let reference: Vec<f64> = fields.map(|x| x.parse().unwrap()).collect();
                assert_eq!(reference.len(), 31);
                for (component, (v, expected)) in actual.zip(reference).enumerate() {
                    let diff = (v - expected).abs() / expected.abs().max(1.);
                    assert!(diff < 5e-6,"{file} spin {config} point {index} component {component}: {v} vs {expected} ({diff:e})");
                    worst = worst.max(diff);
                }
                sampled += 1;
            }
        }
        println!("{file} maximum scaled difference {worst:e}");
        assert_eq!((read_cells, sampled), (25, 36));
    }
}

#[test]
fn truncated_and_inconsistent_records_return_errors() {
    let input = include_bytes!("../../../reference/fixtures/fortran/ffjet_little.dat");
    let work =
        std::env::temp_dir().join(format!("grtrans-ffjet-record-{}.dat", std::process::id()));
    for len in [0, 8, 20, input.len() - 1] {
        std::fs::write(&work, &input[..len]).unwrap();
        assert!(read_ffjet(&work).is_err());
    }
    let mut invalid = *input;
    invalid[8..12].copy_from_slice(&26_i32.to_le_bytes());
    std::fs::write(&work, invalid).unwrap();
    assert!(read_ffjet(&work).is_err());
    let args = grtrans_physics::fluid::FluidArgs {
        dfile: work.to_str().unwrap().into(),
        ..Default::default()
    };
    assert!(grtrans_physics::fluid::try_load_fluid_model("FFJET", 0.375, &args).is_err());
    std::fs::remove_file(work).unwrap();
}
