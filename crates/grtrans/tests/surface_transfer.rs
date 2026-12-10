//! Local driver routines and the normal files.in CLI for a polarized surface.
use grtrans::driver::{transpol, RadTrans};
use grtrans_core::four_vector::FourVector;
use grtrans_geodesics::rays::Ray;
use grtrans_physics::emissivity::Emis;
use std::fs;
use std::process::Command;

fn close(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * b.abs() + 1e-20, "{a:e} vs {b:e}");
}

#[test]
fn native_intensity_copy_and_surface_polarization() {
    let mut lines =
        include_str!("../../../reference/fixtures/fortran/surface_transfer.txt").lines();
    for mode in [1, 4] {
        let mut e = Emis::select(if mode == 1 { "BB" } else { "BBPOL" });
        e.npts = 4;
        e.j = (1..=4)
            .flat_map(|j| {
                (1..=mode).map(move |k| {
                    let sign = if (j + k) % 2 == 0 { 1. } else { -1. };
                    sign * (j * 16 + k) as f64 / 8.
                })
            })
            .collect();
        let mut r = RadTrans::new("delo", 5, mode + 1);
        r.i.fill(-101.);
        r.copy_surface_intensity(&e);
        for (q, values) in r.i.as_chunks::<5>().0.iter().enumerate() {
            let mut row = lines.next().unwrap().split_whitespace();
            assert_eq!(row.next(), Some("I"));
            assert_eq!(row.next().unwrap().parse::<usize>().unwrap(), mode);
            assert_eq!(row.next().unwrap().parse::<usize>().unwrap(), q + 1);
            assert_eq!(
                values.as_slice(),
                row.map(|s| s.parse::<f64>().unwrap()).collect::<Vec<_>>()
            );
        }
        if mode == 4 {
            for (p, stokes) in e.j.as_chunks_mut::<4>().0.iter_mut().enumerate() {
                let j = (p + 1) as f64;
                let ray = Ray {
                    a: -0.4,
                    mu0: 0.61,
                    alpha: 0.125 * j - 1.,
                    beta: if p % 2 == 0 { -0.875 } else { 0.875 },
                    q2: (0.5 * j).powi(2),
                    x: vec![FourVector::flat([0., 3.5 * j, 0.25 + 0.21 * j, 0.])],
                    k: vec![FourVector::flat([1.5, 0.06 * j, -0.042, 0.033 * j])],
                    npts: 1,
                    ..Default::default()
                };
                let original_intensity = stokes[0];
                let (sin, cos, mu) = transpol(&ray, 0, 0.75 + 0.125 * j, stokes, None);
                let mut row = lines.next().unwrap().split_whitespace();
                assert_eq!(row.next(), Some("P"));
                assert_eq!(row.next().unwrap().parse::<usize>().unwrap(), p + 1);
                for actual in [sin, cos, mu].into_iter().chain(stokes.iter().copied()) {
                    close(actual, row.next().unwrap().parse().unwrap(), 4e-6);
                }
                assert!(row.next().is_none());
                let table = grtrans_core::chandra::ChandraTableF32 {
                    mu: vec![0., 1.],
                    i: vec![3., 3.],
                    delta: vec![0.25, 0.25],
                };
                let mut custom = [original_intensity, 0., 0., 1.];
                transpol(&ray, 0, 0.75 + 0.125 * j, &mut custom, Some(&table));
                let intensity = 3. * original_intensity;
                assert_eq!(
                    custom,
                    [
                        intensity,
                        intensity * cos * 0.25,
                        intensity * sin * 0.25,
                        0.
                    ]
                );
            }
        }
    }
    assert!(lines.next().is_none());
}

fn records(mut bytes: &[u8]) -> Vec<&[u8]> {
    let mut result = Vec::new();
    while !bytes.is_empty() {
        let (marker, rest) = bytes.split_at(4);
        let n = u32::from_le_bytes(marker.try_into().unwrap()) as usize;
        let (payload, rest) = rest.split_at(n);
        let (trailer, rest) = rest.split_at(4);
        assert_eq!(marker, trailer);
        result.push(payload);
        bytes = rest;
    }
    result
}

#[test]
fn command_line_writes_the_saved_surface_and_transformed_debug_emissivity() {
    let work = std::env::temp_dir().join(format!("grtrans-surface-camera-{}", std::process::id()));
    fs::create_dir_all(&work).unwrap();
    fs::write(
        work.join("files.in"),
        "&files ifile='surface.in', ofile='surface.dat' /\n",
    )
    .unwrap();
    fs::write(
        work.join("surface.in"),
        include_str!("../../../reference/upstream/surface_camera.in"),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_grtrans"))
        .current_dir(&work)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let binary = fs::read(work.join("surface.dat")).unwrap();
    let actual = records(&binary);
    let reference = records(include_bytes!(
        "../../../reference/fixtures/fortran/surface_camera.dat"
    ));
    assert_eq!(actual.len(), 7);
    assert_eq!(actual[..6], reference[..6]);
    assert_eq!(actual[6].len(), 12 * 11 * 4);
    for (a, b) in actual[6]
        .as_chunks::<4>()
        .0
        .iter()
        .zip(reference[6].as_chunks::<4>().0)
    {
        close(
            f64::from(f32::from_le_bytes(*a)),
            f64::from(f32::from_le_bytes(*b)),
            4e-6,
        );
    }
    let dump = fs::read_to_string(work.join("geodebug.out")).unwrap();
    let rows: Vec<_> = dump.lines().collect();
    let native = include_str!("../../../reference/fixtures/fortran/surface_debug_stokes.txt");
    // Original debug record order is jI, jQ, jU, jV followed here by saved I,Q,U,V.
    for (line, reference) in [29, 31, 42, 32, 37, 38, 39, 40]
        .into_iter()
        .zip(native.lines())
    {
        close(
            rows[line - 1].trim().parse().unwrap(),
            reference.parse().unwrap(),
            4e-6,
        );
    }
    fs::remove_dir_all(work).unwrap();
}
