//! The public test_kerr program at upstream GRTRANS c76cb11.
use grtrans::inputs::{read_inputs, Inputs};
use grtrans::run::load_input_fluid;
use grtrans_core::four_vector::FourVector;
use grtrans_core::kerr::{calc_kappapw, calc_polar_psi, comoving_ortho_with_basis, ComovingBasis};
use grtrans_geodesics::rays::{initialize_geodesic, initialize_pixels};
use grtrans_physics::fluid::{get_fluid_vars, initialize_fluid_model};
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

fn write_ray(inp: &Inputs, out: &mut impl Write) -> Result<[f64; 5], Box<dyn Error>> {
    // The original program inspects pixel 6258 (one-based) at the first inclination.
    const PIXEL: usize = 6257;
    let [nx, ny, nup] = inp.nn;
    if nx <= 0 || ny <= 0 || nup <= 0 || nx.checked_mul(ny).is_none_or(|n| n <= PIXEL as i64) {
        return Err(
            "test_kerr requires positive camera dimensions and at least 6258 pixels".into(),
        );
    }
    if !matches!(inp.standard, 1 | 2) {
        return Err("test_kerr needs camera standard 1 or 2".into());
    }
    let [a1, a2, b1, b2] = inp.gridvals;
    let camera = initialize_pixels(
        true,
        inp.standard,
        inp.mumin,
        inp.phi0,
        inp.spin,
        inp.uout,
        inp.uin,
        inp.rcut,
        inp.nrotype,
        a1,
        a2,
        b1,
        b2,
        nx as usize,
        ny as usize,
        nup as usize,
    );
    let (mut ray, status) = initialize_geodesic(&camera, PIXEL);
    if status < 0 || ray.npts == 0 {
        return Err("test_kerr pixel produced an invalid or empty geodesic".into());
    }
    let mut model = load_input_fluid(inp)?;
    let mut fluid = initialize_fluid_model(&model, ray.npts);
    get_fluid_vars(&mut model, &ray.x, &ray.k, ray.a, &mut fluid);
    writeln!(
        out,
        "{} {} {} {} {} {} {}",
        ray.alpha, ray.beta, ray.a, ray.mu0, ray.sm, ray.su, ray.npts
    )?;
    let mut table = Vec::with_capacity(ray.npts);
    let mut max = [0_f64; 5];
    for i in 0..ray.npts {
        let r = ray.x[i].data[1];
        let theta = ray.x[i].data[2];
        let mut basis = ComovingBasis::default();
        let frame = comoving_ortho_with_basis(
            r,
            theta,
            ray.a,
            ray.alpha,
            ray.beta,
            ray.mu0,
            &mut fluid.u[i],
            &mut fluid.b[i],
            &mut ray.k[i],
            Some(&mut basis),
        );
        let k = ray.k[i];
        let (_, c2psi, _) = calc_polar_psi(
            r,
            theta.cos(),
            ray.q2,
            ray.a,
            ray.alpha,
            ray.beta,
            frame.g,
            ray.mu0,
            &k,
        );
        let screen = FourVector::new(basis.polarization, k.metric);
        let (_, imag) = calc_kappapw(ray.a, r, theta.cos(), &k, &screen);
        let perpendicular = (0..3)
            .map(|j| basis.projected[j] * basis.wave[j + 1])
            .sum::<f64>();
        let residuals = [
            c2psi - frame.c2xi,
            frame.c2xi * frame.c2xi + frame.s2xi * frame.s2xi - 1.,
            k.dot(&k),
            perpendicular,
            ray.beta - imag,
        ];
        for (largest, error) in max.iter_mut().zip(residuals) {
            *largest = largest.max(error.abs());
        }
        let mut values = [0.; 36];
        values[..4].copy_from_slice(&ray.x[i].data);
        values[4] = f64::from(ray.tprarr[i]);
        values[5] = f64::from(ray.tpmarr[i]);
        values[6..10].copy_from_slice(&k.data);
        values[10..14].copy_from_slice(&fluid.u[i].data);
        values[14..18].copy_from_slice(&fluid.b[i].data);
        values[18..22].copy_from_slice(&[frame.ang, frame.g, frame.s2xi, frame.c2xi]);
        values[22..25].copy_from_slice(&basis.polarization[1..]);
        values[25..28].copy_from_slice(&basis.projected);
        values[28..32].copy_from_slice(&basis.field);
        values[32..].copy_from_slice(&basis.wave);
        table.push(values);
    }
    for field in 0..36 {
        for point in &table {
            write!(out, " {:.16e}", point[field])?;
        }
        writeln!(out)?;
    }
    Ok(max)
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args_os().skip(1);
    let deck = PathBuf::from(args.next().unwrap_or_else(|| "inputs.in".into()));
    let dir = PathBuf::from(args.next().unwrap_or_else(|| ".".into()));
    if args.next().is_some() {
        return Err("usage: kerr_diagnostic [inputs.in] [output-directory]".into());
    }
    let inp = read_inputs(&deck);
    let mut ray = Vec::new();
    let summary = write_ray(&inp, &mut ray)?;
    std::fs::write(dir.join("test_kerr.out"), ray)?;
    let mut unit = BufWriter::new(File::create(dir.join("unit_test_kerr.out"))?);
    for v in summary {
        write!(unit, " {v:.16e}")?;
    }
    writeln!(unit)?;
    Ok(unit.flush()?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn numbers(row: &str) -> Vec<f64> {
        row.split_whitespace().map(|v| v.parse().unwrap()).collect()
    }

    #[test]
    fn public_kerr_reference_files() {
        let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures");
        let mut inp = read_inputs(&fixtures.join("thindisk/inputs.in"));
        for (case, standard, nup) in [("surface", 2, 1), ("volume", 1, 16)] {
            inp.standard = standard;
            inp.nn[2] = nup;
            let mut out = Vec::new();
            let summary = write_ray(&inp, &mut out).unwrap();
            let out = String::from_utf8(out).unwrap();
            let native =
                std::fs::read_to_string(fixtures.join(format!("fortran/public_kerr_{case}.txt")))
                    .unwrap();
            let mut expected = native.lines();
            let mut count = 0;
            for (field, row) in out.lines().enumerate() {
                let reference = numbers(expected.next().unwrap());
                let values = numbers(row);
                assert_eq!(values.len(), reference.len());
                for (i, (actual, want)) in values.into_iter().zip(reference).enumerate() {
                    let tol = match field {
                        0 | 5 | 6 => 1e-13,
                        1..=4 | 7..=10 => 2e-8,
                        _ => 1e-6,
                    };
                    assert!(
                        (actual - want).abs() <= tol * want.abs().max(1.0),
                        "{case} row {field} sample {i}: {actual} vs {want}"
                    );
                }
                count += 1;
            }
            assert_eq!(count, 37);
            let expected_summary = numbers(expected.next().unwrap());
            assert_eq!(expected_summary.len(), 5);
            assert!(expected.next().is_none());
            for ((actual, want), tol) in summary
                .into_iter()
                .zip(expected_summary)
                .zip([3e-7, 2e-14, 5e-11, 2e-7, 5e-7])
            {
                assert!(
                    (actual - want).abs() <= tol,
                    "{case} residual: {actual} vs {want}"
                );
            }
            if case == "surface" {
                assert!(summary[0] < 1e-2 && summary[1..].iter().all(|v| *v < 1e-6));
            }
        }
    }
}
