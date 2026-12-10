//! Reproduce the public Fortran test_harm and test_ffjet plane diagnostics.
use grtrans::inputs::load_model_from_file;
use grtrans_core::{kerr::calc_rms, FourVector};
use grtrans_physics::fluid::{get_fluid_vars, initialize_fluid_model, FluidArgs, LoadedFluid};
use std::error::Error;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

struct Plane {
    radius: Vec<f32>,
    height: Vec<f32>,
    density: Vec<f32>,
    pressure: Vec<f32>,
    field_squared: Vec<f64>,
    summary: [f64; 3],
}

fn sample(mut loaded: LoadedFluid, spin: f32) -> Plane {
    const N: usize = 128;
    let jet = loaded.name == "FFJET";
    let inner = calc_rms(f64::from(spin)) as f32;
    let axis = |i: usize, lo: f32, hi: f32| {
        if jet {
            lo * (i as f32 / (N - 1) as f32 * (hi / lo).ln()).exp()
        } else {
            lo + (hi - lo) * i as f32 / (N - 1) as f32
        }
    };
    let mut radius = Vec::with_capacity(N * N);
    let mut height = Vec::with_capacity(N * N);
    let mut x = Vec::with_capacity(N * N);
    for j in 0..N {
        let z = if jet {
            axis(j, inner, 100.)
        } else {
            axis(j, -10., 10.)
        };
        for i in 0..N {
            let r = axis(i, inner, 25.);
            radius.push(r);
            height.push(z);
            let spherical = (r * r + z * z).sqrt();
            x.push(FourVector::flat([
                if jet { 0. } else { -100. },
                spherical.into(),
                (z / spherical).acos().into(),
                0.,
            ]));
        }
    }
    let mut f = initialize_fluid_model(&loaded, x.len());
    get_fluid_vars(&mut loaded, &x, &[], f64::from(spin), &mut f);
    let field_squared = f.b.iter().map(|b| b.dot(b)).collect();
    let min_density = f.rho.iter().copied().fold(f32::INFINITY, f32::min);
    let mut norm_error = 0_f64;
    let mut orth_error = 0_f64;
    let horizon = 1. + (1. - spin * spin).sqrt();
    for ((u, b), &r) in f.u.iter().zip(&f.b).zip(&radius) {
        if jet || r > horizon {
            norm_error = norm_error.max((u.dot(u) + 1.).abs());
            orth_error = orth_error.max(u.dot(b).abs());
        }
    }
    if !jet {
        // The HARM program reduces the two errors after assignment to REAL arrays.
        norm_error = f64::from(norm_error as f32);
        orth_error = f64::from(orth_error as f32);
    }
    Plane {
        radius,
        height,
        density: f.rho,
        pressure: f.p,
        field_squared,
        summary: [min_density.into(), norm_error, orth_error],
    }
}

fn record(out: &mut impl Write, values: impl IntoIterator<Item = f64>) -> io::Result<()> {
    for x in values {
        write!(out, " {x:.16e}")?;
    }
    writeln!(out)
}

fn output(plane: &Plane, model: &str, spin: f32, dir: &Path) -> io::Result<()> {
    let mut out = BufWriter::new(File::create(dir.join(format!("test_{model}.out")))?);
    writeln!(out, "{} {spin:.9e}", plane.radius.len())?;
    record(
        &mut out,
        plane
            .radius
            .iter()
            .chain(&plane.height)
            .copied()
            .map(f64::from),
    )?;
    record(
        &mut out,
        plane
            .density
            .iter()
            .chain(&plane.pressure)
            .copied()
            .map(f64::from),
    )?;
    record(&mut out, plane.field_squared.iter().copied())?;
    out.flush()?;
    let mut summary = BufWriter::new(File::create(dir.join(format!("unit_test_{model}.out")))?);
    record(&mut summary, plane.summary)?;
    summary.flush()
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let model = args.next().unwrap_or_default().to_ascii_lowercase();
    let spin = match model.as_str() {
        "ffjet" => 0.998_f32,
        "harm" => 0.9375_f32,
        _ => return Err("usage: fluid_plane <harm|ffjet> [model.in] [output-directory]".into()),
    };
    let input = args.next().map(PathBuf::from);
    let dir = PathBuf::from(args.next().unwrap_or_else(|| ".".into()));
    if args.next().is_some() {
        return Err("unexpected argument after the output directory".into());
    }
    let loaded = load_model_from_file(
        &model.to_ascii_uppercase(),
        f64::from(spin),
        input.as_deref(),
        FluidArgs::default(),
    )?;
    let plane = sample(loaded, spin);
    output(&plane, &model, spin, &dir)?;
    println!(
        "minimum density {:.8e}, maximum |u·u + 1| {:.8e}, maximum |u·b| {:.8e}",
        plane.summary[0], plane.summary[1], plane.summary[2]
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use grtrans_physics::fluid::try_load_fluid_model;

    #[test]
    fn reproduces_the_two_native_fluid_plane_diagnostics() {
        let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../reference/fixtures");
        let fixture = include_str!("../../../reference/fixtures/fortran/fluid_planes.txt");
        for (name, spin, dump, peaks) in [
            (
                "ffjet",
                0.998_f32,
                "ffjet/m87bl09rfp10xi5a998fluidvars.bin",
                [25., 100., 5.12, 0., 0.713],
            ),
            (
                "harm",
                0.9375_f32,
                "harm/dump",
                [25., 10., 0.489, 0.00546, 0.00643],
            ),
        ] {
            let args = FluidArgs {
                dfile: data.join(dump).to_str().unwrap().to_string(),
                indf: 40,
                nt: 1,
                ..Default::default()
            };
            let model =
                try_load_fluid_model(&name.to_ascii_uppercase(), spin.into(), &args).unwrap();
            let plane = sample(model, spin);
            assert_eq!(plane.radius.len(), 128 * 128);
            let mut tested = 0;
            for line in fixture.lines() {
                let mut fields = line.split_whitespace();
                if fields.next() != Some(name) {
                    continue;
                }
                let key = fields.next().unwrap();
                let expected = fields
                    .map(|s| s.parse::<f64>().unwrap())
                    .collect::<Vec<_>>();
                if key == "summary" {
                    let tolerances = [1e-5, if name == "ffjet" { 0.003 } else { 0.001 }, 0.001];
                    assert_eq!(expected.len(), 3);
                    for ((v, want), tol) in plane.summary.into_iter().zip(expected).zip(tolerances)
                    {
                        assert!(
                            (v - want).abs() <= tol * want.abs(),
                            "{name} {key}: {v} vs {want}"
                        );
                    }
                } else {
                    let i: usize = key.parse().unwrap();
                    let actual = [
                        f64::from(plane.radius[i]),
                        f64::from(plane.height[i]),
                        f64::from(plane.density[i]),
                        f64::from(plane.pressure[i]),
                        plane.field_squared[i],
                    ];
                    assert_eq!(expected.len(), 5);
                    for ((v, want), peak) in actual.into_iter().zip(expected).zip(peaks) {
                        assert!(
                            (v - want).abs() <= 1e-5 * peak,
                            "{name} {key}: {v} vs {want}"
                        );
                    }
                    tested += 1;
                }
            }
            assert!(tested >= 35);
        }
    }
}
