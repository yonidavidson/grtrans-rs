"""Make the pinned internal synchrotron fits callable for a direct native comparison."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PARENTS = ("polsynchpl", "synchpl", "polsynchth", "sympolemisth", "synchemis", "synchbinemis")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("--fc", default="gfortran")
    parser.add_argument("--out", type=Path, default=HERE.parent / "fixtures/fortran/synchrotron_fits.txt")
    args = parser.parse_args()
    source = args.upstream.resolve()
    raw = (source / "polsynchemis.f90").read_bytes()
    if hashlib.sha256(raw).hexdigest() != "928ab4304e3c0cbf572e05dc2a64800aea92b4f09040af1f49f7f284cafc1842":
        raise ValueError("expected polsynchemis.f90 from GRTRANS c76cb11")
    text = raw.decode()
    with TemporaryDirectory() as temp:
        work = Path(temp)
        modules = []
        for name in PARENTS:
            parent = re.search(rf"^\s*subroutine {name}\(.*?^\s*end subroutine {name}\s*$", text, re.I | re.M | re.S)
            if not parent:
                raise ValueError(name)
            # Only the visibility changes. Keep each parent's original function bodies.
            fits = re.split(r"^\s*contains\s*$", parent[0], maxsplit=1, flags=re.I | re.M)[1]
            fits = re.split(rf"^\s*end subroutine {name}\s*$", fits, flags=re.I | re.M)[0]
            modules.append(f"module fits_{name}\nuse polsynchemis\nuse phys_constants, only: pi\ncontains\n{fits}\nend module\n")
        (work / "fits.f90").write_text("\n".join(modules))
        subprocess.run([args.fc, "-O0", "-fcheck=bounds", "-fopenmp", str(source / "phys_constants.f90"),
                        str(source / "bessel.f90"), str(source / "polsynchemis.f90"), "fits.f90",
                        str(HERE / "synchrotron_fits.f90"), "-o", "driver"], cwd=work, check=True)
        result = subprocess.run([str(work / "driver")], cwd=work, check=True, stdout=subprocess.PIPE)
        args.out.write_bytes(result.stdout)


if __name__ == "__main__":
    main()
