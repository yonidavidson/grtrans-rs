"""Regenerate the native hotspot, HARM-family and KORAL plasma fixtures."""

import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path, help="built c76cb11 tree with libgrtrans.a and GNU Fortran module files")
    parser.add_argument("output", type=Path, help="directory for the three generated text files")
    args = parser.parse_args()
    upstream = args.upstream.resolve()
    archive = upstream / "libgrtrans.a"
    revision = subprocess.check_output(["git", "-C", upstream, "rev-parse", "HEAD"], text=True).strip()
    if revision != "c76cb11fa1396516f38ba6f972c68fbb5b5ae984":
        parser.error(f"expected upstream c76cb11, found {revision}")
    if not archive.is_file():
        parser.error(f"missing {archive}; build the upstream library first")

    fc = shlex.split(os.environ.get("FC", "gfortran"))
    flags = ["-O0", "-fcheck=bounds", "-fopenmp", "-std=legacy", "-ffree-line-length-none", "-I", str(upstream)]
    libs = shlex.split(os.environ.get("CFITSIO_LIBS", "-lcfitsio"))
    drivers = Path(__file__).resolve().parent
    modules = ["phys_constants", "class_four_vector", "kerr", "fluid_model_hotspot",
               "fluid_model_hotspot_schnittman", "fluid"]
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for module in modules:
            subprocess.run([*fc, *flags, "-c", upstream / f"{module}.f90"], cwd=work, check=True)
        objects = [f"{module}.o" for module in modules]
        names = ["hotspot_fluid", "harm_plasma", "koral_plasma"]
        for name in names:
            exe = work / name
            subprocess.run([*fc, *flags, drivers / f"{name}.f90", *objects, archive, *libs, "-o", exe],
                           cwd=work, check=True)
            if name == "harm_plasma":
                with (work / f"{name}.txt").open("wb") as stream:
                    subprocess.run([exe], cwd=work, stdout=stream, check=True)
            else:
                subprocess.run([exe], cwd=work, check=True)
        args.output.mkdir(parents=True, exist_ok=True)
        for name in names:
            shutil.copyfile(work / f"{name}.txt", args.output / f"{name}.txt")


if __name__ == "__main__":
    main()
