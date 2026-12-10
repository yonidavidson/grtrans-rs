//! The original STANDARD=99 camera dialogue in INITIALIZE_CAMERA_GEOKERR.
use std::{
    fs::File,
    io::{self, BufRead, Write},
};

#[derive(Debug)]
pub struct PromptedCamera {
    pub spin: f64,
    pub mu0: f64,
    pub bounds: [f64; 4],
    pub rcut: f64,
    pub nrotype: i32,
    pub dimensions: [usize; 3],
}

struct Dialogue<R, W> {
    input: R,
    output: W,
}

impl<R: BufRead, W: Write> Dialogue<R, W> {
    fn line(&mut self) -> io::Result<String> {
        let mut line = String::new();
        if self.input.read_line(&mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "incomplete geokerr camera input",
            ));
        }
        Ok(line)
    }

    fn ask(&mut self, message: &str) -> io::Result<()> {
        writeln!(self.output, "{message}")?;
        self.output.flush()
    }

    fn values<T: std::str::FromStr, const N: usize>(
        &mut self,
        message: &str,
    ) -> io::Result<[T; N]> {
        self.ask(message)?;
        let mut values = Vec::with_capacity(N);
        while values.len() < N {
            let line = self.line()?;
            for word in line
                .split(['!', '\n'])
                .next()
                .unwrap_or("")
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter(|s| !s.is_empty())
            {
                values.push(word.replace(['d', 'D'], "e").parse().map_err(|_| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("invalid camera input {word:?}"),
                    )
                })?);
                if values.len() == N {
                    break;
                }
            }
        }
        Ok(values.try_into().ok().unwrap())
    }
}

/// Read the seven camera parameters in upstream prompt order. A circular
/// grid keeps the caller's inner radius (bounds[0]). A rectangular one
/// keeps the caller's radial cutoff in the optional saved parameter file.
pub fn prompt_camera(
    input: impl BufRead,
    output: impl Write,
    mut bounds: [f64; 4],
    mut rcut: f64,
) -> io::Result<PromptedCamera> {
    let mut dialog = Dialogue { input, output };
    let spin = loop {
        let [a] = dialog.values::<f64, 1>("Dimensionless black hole spin:")?;
        if a.abs() < 1. {
            break a;
        }
        dialog.ask("Spin must be between -1 and 1.")?;
    };
    let mu0 = loop {
        let [mu] = dialog.values::<f64, 1>("Initial polar angle (cosine):")?;
        if mu.abs() <= 1. {
            break mu;
        }
        dialog.ask("The cosine must be between -1 and 1.")?;
    };
    let [nrotype] =
        dialog.values::<i32, 1>("Type of grid at infinity: Circular (1), Square (2)")?;
    match nrotype {
        1 => {
            [rcut] = dialog.values("Outer radius of grid at infinity:")?;
            if !(bounds[0] > 0. && rcut.is_finite() && rcut >= bounds[0]) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "circular grid requires 0 < alpha_min <= rcut",
                ));
            }
        }
        2 => {
            bounds =
                dialog.values("Grid boundaries as alpha min, alpha max, beta min, beta max:")?;
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "grid type must be 1 or 2",
            ))
        }
    }
    let [nx, ny] = dialog
        .values::<usize, 2>("Number of geodesics as NRO, NPHI (circular) or NX, NY (square):")?;
    let [steps] = dialog.values::<usize, 1>("Number of points per geodesic:")?;
    if nx == 0
        || ny == 0
        || steps == 0
        || nx.checked_mul(ny).is_none()
        || !bounds.iter().all(|v| v.is_finite())
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid camera dimensions or grid bounds",
        ));
    }
    let [save] = dialog.values::<i32, 1>("Save inputs for later use? (1 Yes, 0 No)")?;
    if save != 0 {
        dialog.ask("Enter name of input file to save:")?;
        let path = dialog.line()?;
        let mut file = File::create(path.trim().trim_matches(['\'', '"']))?;
        let [a1, a2, b1, b2] = bounds;
        writeln!(
            file,
            "1\n{mu0}\n{spin}\n{rcut}\n{nrotype}\n{a1} {a2} {b1} {b2}\n{nx} {ny} {steps}"
        )?;
    }
    let [terminal] = dialog.values::<i32, 1>("Output to terminal or file? (1 Terminal)")?;
    if terminal != 1 {
        dialog.ask("The upstream camera returns arrays. The caller selects the output file.")?;
    }
    Ok(PromptedCamera {
        spin,
        mu0,
        bounds,
        rcut,
        nrotype,
        dimensions: [nx, ny, steps],
    })
}
