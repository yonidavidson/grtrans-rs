//! grtrans-rs command-line driver.
//!
//! Mirrors the upstream `grtrans` program: reads `files.in` (ifile/ofile)
//! and the input deck, runs the ray tracing, and writes the output.
//! Output is plain binary (`cflag=0`) or FITS (`cflag=1`).

use grtrans::{fits, inputs, run};
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let files_in = if args.len() > 1 {
        PathBuf::from(&args[1])
    } else {
        PathBuf::from("files.in")
    };
    let (ifile, ofile) = inputs::read_files_in(&files_in);
    println!("grtrans-rs: ifile={ifile} ofile={ofile}");
    let mut inp = inputs::read_inputs(&PathBuf::from(&ifile));
    inp.apply_fortran_fluid_string_width();
    if inp.standard == 99 {
        let camera = grtrans_geodesics::geokerr::prompt::prompt_camera(
            std::io::stdin().lock(),
            std::io::stdout().lock(),
            inp.gridvals,
            inp.rcut,
        )
        .unwrap_or_else(|err| {
            eprintln!("grtrans: {err}");
            std::process::exit(1);
        });
        inp.standard = 1;
        inp.spin = camera.spin;
        inp.mumin = camera.mu0;
        inp.mumax = camera.mu0;
        inp.nmu = 1;
        inp.nrotype = camera.nrotype;
        inp.gridvals = camera.bounds;
        inp.rcut = camera.rcut;
        inp.nn = camera
            .dimensions
            .map(|v| i64::try_from(v).unwrap_or(i64::MAX));
    }
    let images = run::try_run(&inp).unwrap_or_else(|err| {
        eprintln!("grtrans: {err}");
        std::process::exit(1);
    });
    if inp.cflag == 1 {
        fits::write_fits(&images, &inp, &PathBuf::from(&ofile)).expect("writing FITS output");
    } else {
        run::write_binary(&images, &PathBuf::from(&ofile)).expect("writing output");
    }
    println!("wrote {} image(s) to {ofile}", images.len());
}
