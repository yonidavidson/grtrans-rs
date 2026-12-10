"""Regenerate standard camera initializations with the c76cb11 Fortran source."""
import argparse
import hashlib
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = args.upstream.resolve() / "geokerr_wrapper.f"
    data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != "23967182e4c2ce5f3048e194228ace78c8ef1204d783d13ccd8c4e0ef4a6e598":
        parser.error("expected geokerr_wrapper.f from c76cb11")
    driver = Path(__file__).with_name("geokerr_camera.f90").resolve()
    flags = ["-O0", "-std=legacy", "-ffixed-line-length-132", "-fcheck=bounds"]
    fc = shlex.split(os.environ.get("FC", "gfortran"))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        exe = work / "camera"
        def build(path):
            subprocess.run([*fc, *flags, path, driver, "-o", exe], cwd=work, check=True)

        build(source)
        ordinary = subprocess.check_output([exe], cwd=work)
        # The circular-grid routine indexes these work arrays by radius.
        # At NUP=1 with several rings the original bounds-checked build stops.
        old = b"DOUBLE PRECISION, DIMENSION(NUP) :: RO,WRO"
        assert data.count(old) == 1
        corrected = work / source.name
        corrected.write_bytes(data.replace(old, old.replace(b"(NUP)", b"(NRO)")))
        build(corrected)
        if subprocess.check_output([exe], cwd=work) != ordinary:
            raise ValueError("workspace dimension changed a defined camera result")
        extra = subprocess.check_output([exe, "extra"], cwd=work)
        args.output.write_bytes(ordinary + extra.replace(b"camera ", b"resized "))


if __name__ == "__main__":
    main()
