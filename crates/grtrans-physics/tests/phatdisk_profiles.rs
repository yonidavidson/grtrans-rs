//! Full PHATDISK tables and local spectra for three spins. The file is written
//! by reference/upstream/phatdisk_profiles.f90 using native GRTRANS routines.
use grtrans_core::kerr::krolikc;
use grtrans_physics::models::phatdisk::{init_phatdisk, phatdisk_vals, PhatdiskState};
use grtrans_physics::models::thindisk::{init_thindisk, thindisk_vals, ThindiskState};

const REFERENCE: &str = include_str!("../../../reference/fixtures/fortran/phatdisk_profiles.txt");

fn row<const N: usize>(lines: &mut std::str::Lines<'_>, tag: &str, indices: &[usize]) -> [f64; N] {
    let mut fields = lines.next().unwrap().split_whitespace();
    assert_eq!(fields.next(), Some(tag));
    for &index in indices {
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), index);
    }
    let data = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    assert!(fields.next().is_none());
    data
}

fn check(actual: f64, expected: f64, absolute_floor: f64) {
    if expected.is_nan() {
        assert!(actual.is_nan());
    } else {
        // Different libm/compiler builds affect single-precision temperatures
        // and the exponential tail. Retain sensitivity at subnormal fluxes.
        let limit = 3e-5 * expected.abs() + absolute_floor;
        assert!(
            (actual - expected).abs() <= limit,
            "{actual:e} vs {expected:e}, limit {limit:e}"
        );
    }
}

#[test]
fn native_disk_tables_and_interpolated_spectra() {
    let mut lines = REFERENCE.lines();
    let mut disk = PhatdiskState::new(ThindiskState::default());
    for config in 1..=3 {
        let spin = (config as f32 - 2.) * 0.875;
        let nw = 16 + config * 3;
        let nf = if config == 3 { 1 } else { config + 6 };
        let nr = 8 + config * 4;
        init_thindisk(&mut disk.thin, spin, 0.072, 12.5, -1., 1e8);
        assert_eq!(
            row(&mut lines, "D", &[config]),
            [disk.thin.mbh, disk.thin.mdot, disk.thin.rin, disk.thin.rout].map(f64::from)
        );
        disk.nw = nw as i32;
        disk.nr = nr as i32;
        disk.nfreq_tab = nf as i32;
        disk.wmin = 0.002;
        disk.wmax = 600.;
        disk.fmin = 2.4e14;
        disk.fmax = 8.8e17;
        disk.rmax = 170.;
        disk.sigt = 0.32;
        disk.fcol = 1.8;
        init_phatdisk(&mut disk, spin);
        for (tag, grid) in [("W", &disk.w), ("F", &disk.freq_tab)] {
            for (j, &x) in grid.iter().enumerate() {
                let [expected] = row(&mut lines, tag, &[config, j + 1]);
                assert!((f64::from(x) - expected).abs() <= 4e-7 * expected);
            }
        }
        let (temperatures, omegas) =
            thindisk_vals(&mut disk.thin, &disk.r_tab, &vec![0.; nr], spin);
        for j in 0..nr {
            let [r, omega, temp, correction] = row(&mut lines, "R", &[config, j + 1]);
            check(f64::from(disk.r_tab[j]), r, 0.);
            check(f64::from(disk.om_tab[j]), omega, 0.);
            check(f64::from(omegas[j]), omega, 0.);
            check(f64::from(temperatures[j]), temp, 0.);
            check(krolikc(r, f64::from(spin)), correction, 2e-6);
            for k in 0..nf {
                let [flux] = row(&mut lines, "T", &[config, j + 1, k + 1]);
                check(disk.fnu_tab[j * nf + k], flux, 0.);
            }
        }
        for j in 1..=2 * (nr - 1) {
            let [r, omega] = row(&mut lines, "P", &[config, j]);
            let (flux, rotation) = phatdisk_vals(&disk, &[r as f32], spin);
            check(f64::from(rotation[0]), omega, 0.);
            for (k, &value) in flux.iter().enumerate() {
                let [expected] = row(&mut lines, "I", &[config, j, k + 1]);
                check(f64::from(value), expected, f64::from(f32::from_bits(1)));
            }
        }
        disk.release_tables();
        for capacity in [
            disk.w.capacity(),
            disk.freq_tab.capacity(),
            disk.r_tab.capacity(),
            disk.om_tab.capacity(),
            disk.fnu_tab.capacity(),
        ] {
            assert_eq!(capacity, 0);
        }
    }
    assert!(lines.next().is_none());
}
