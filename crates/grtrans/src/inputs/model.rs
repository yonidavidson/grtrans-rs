//! Standalone namelists read by the individual Fortran fluid modules.
use super::{as_string, namelist::try_parse_namelists, Block};
use grtrans_physics::fluid::{try_load_fluid_model, FluidArgs, LoadedFluid};
use std::path::Path;

struct Schema {
    file: &'static str,
    group: &'static str,
    fields: &'static str,
    path_width: usize,
}

impl Schema {
    fn for_model(name: &str) -> Result<Self, String> {
        let (file, group, fields, path_width) = match name {
            "THINDISK" => ("thindisk.in", "thindisk", "mbh mdot", 0),
            "PHATDISK" => (
                "phatdisk.in",
                "phatdisk",
                "nw wmin wmax nfreq_tab fmin fmax rmax nr sigt fcol",
                0,
            ),
            "FFJET" => ("ffjet.in", "ffjet", "dfile", 40),
            "NUMDISK" => ("numdisk.in", "numdisk", "dfile tscl rscl", 40),
            "HOTSPOT" => ("hotspot.in", "hotspot", "rspot r0spot n0spot bl06", 0),
            "SCHNITTMAN" => ("hotspot.in", "hotspot", "rspot r0spot n0spot", 0),
            "HARM" => ("harm.in", "harm", "dfile hfile nt indf", 40),
            "HARMPI" | "HARM3D" | "IHARM" => ("harm.in", "harm", "dfile hfile nt indf gfile", 100),
            "KORAL" | "KORALNTH" | "KORAL3D" | "KORAL3D_DISK" | "KORAL3D_TOPJET"
            | "KORAL3D_BOTJET" => ("koral.in", "harm", "dfile hfile nt indf", 100),
            "MB09" => (
                "mb09.in",
                "mb09",
                "dfile gfile nt nfiles indf jonfix offset sim",
                100,
            ),
            "THICKDISK" => (
                "thickdisk.in",
                "thickdisk",
                "dfile gfile nt nfiles indf jonfix offset sim dindf magcrit",
                300,
            ),
            _ => return Err(format!("{name} has no upstream model namelist")),
        };
        Ok(Self {
            file,
            group,
            fields,
            path_width,
        })
    }

    fn apply(&self, args: &mut FluidArgs, block: &Block) -> Result<(), String> {
        for (key, raw) in block {
            if !self.fields.split_whitespace().any(|name| name == key) {
                return Err(format!("unknown field {key} in &{}", self.group));
            }
            let value = &raw[0];
            let invalid = || format!("invalid {key}={value} in &{}", self.group);
            let int = || value.parse::<i32>().map_err(|_| invalid());
            // The standalone modules declare default REAL, including the hotspot parameters.
            let real = || {
                value
                    .replace(['D', 'd'], "e")
                    .parse::<f32>()
                    .map(f64::from)
                    .map_err(|_| invalid())
            };
            let string = |width| {
                as_string(value)
                    .chars()
                    .take(width)
                    .collect::<String>()
                    .trim_end()
                    .to_owned()
            };
            match key.as_str() {
                "dfile" => args.dfile = string(self.path_width),
                "gfile" => args.gfile = string(self.path_width),
                "hfile" => args.hfile = string(self.path_width),
                "sim" => args.sim = string(if self.group == "thickdisk" { 40 } else { 100 }),
                "nt" => args.nt = int()?,
                "indf" => args.indf = int()?,
                "nfiles" => args.nfiles = int()?,
                "jonfix" => args.jonfix = int()?,
                "offset" => args.offset = int()?,
                "dindf" => args.dindf = int()?,
                "magcrit" => args.magcrit = int()?,
                "bl06" => args.bl06 = int()?,
                "nw" => args.nw = int()?,
                "nr" => args.nr = int()?,
                "nfreq_tab" => args.nfreq_tab = int()?,
                "rspot" => args.rspot = real()?,
                "r0spot" => args.r0spot = real()?,
                "n0spot" => args.n0spot = real()?,
                "tscl" => args.tscl = real()?,
                "rscl" => args.rscl = real()?,
                "mbh" => args.mbh = real()?,
                "mdot" => args.mdot = real()?,
                "rmax" => args.rmax = real()?,
                "wmin" => args.wmin = real()?,
                "wmax" => args.wmax = real()?,
                "fmin" => args.fmin = real()?,
                "fmax" => args.fmax = real()?,
                "sigt" => args.sigt = real()?,
                "fcol" => args.fcol = real()?,
                _ => unreachable!("all declared fields have a corresponding FluidArgs member"),
            }
        }
        Ok(())
    }
    fn read(&self, path: &Path, args: &mut FluidArgs) -> Result<(), String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let blocks = try_parse_namelists(&text, Some(self.group), |_, key| {
            Some(match key {
                "dfile" => (self.path_width, args.dfile.as_str()),
                "gfile" => (self.path_width, args.gfile.as_str()),
                "hfile" => (self.path_width, args.hfile.as_str()),
                "sim" => (
                    if self.group == "thickdisk" { 40 } else { 100 },
                    args.sim.as_str(),
                ),
                _ => return None,
            })
        })
        .map_err(|e| format!("{}: {e}", path.display()))?;
        let block = blocks
            .get(self.group)
            .ok_or_else(|| format!("{}: missing &{}", path.display(), self.group))?;
        self.apply(args, block)
            .map_err(|e| format!("{}: {e}", path.display()))
    }
}

/// Apply the standalone module's namelist to an initial state. Pass `None` to use
/// the upstream default filename in the working directory. A named PHATDISK file
/// supplies both groups, while the default reads thindisk.in and phatdisk.in.
pub fn read_model_inputs(
    name: &str,
    path: Option<&Path>,
    mut args: FluidArgs,
) -> Result<FluidArgs, String> {
    let schema = Schema::for_model(name)?;
    if name == "PHATDISK" {
        let thin = Schema::for_model("THINDISK")?;
        thin.read(path.unwrap_or(Path::new(thin.file)), &mut args)?;
    }
    schema.read(path.unwrap_or(Path::new(schema.file)), &mut args)?;
    Ok(args)
}

/// Initialize a fluid model from its standalone namelist and existing dump format.
pub fn load_model_from_file(
    name: &str,
    spin: f64,
    path: Option<&Path>,
    initial: FluidArgs,
) -> Result<LoadedFluid, String> {
    let args = read_model_inputs(name, path, initial)?;
    try_load_fluid_model(name, spin, &args)
}
