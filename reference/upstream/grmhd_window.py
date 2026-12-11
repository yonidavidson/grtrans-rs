"""Compare Rust fluid samples on generated simulations, or regenerate their native references."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests/python"))
from test_harm3d import write_snapshot
from test_iharm import write_iharm
from test_mb09 import write_mb09
from test_thickdisk import write_thickdisk

CASES = ("harm3d", "mb09", "thickdisk", "thickdisk_mb09grid", "iharm_mks", "iharm_mks_heated",
         "iharm_mmks", "iharm_mmks_heated")


def compare(case, native_dir):
    model = case.split("_")[0]
    grid = "thickdisk7grid.bin" if case == "thickdisk_mb09grid" else "grid"
    fixture = ROOT / "reference/fixtures/fortran" / f"fluid_window_{case}.txt"
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for index in range(39, 47):
            if model == "iharm":
                write_iharm(work, index, "mmks" in case, case.endswith("_heated"))
            elif model == "harm3d":
                write_snapshot(work, index=index, evolving=True)
            elif model == "thickdisk":
                write_thickdisk(work, index)
            else:
                write_mb09(work, index)
        if native_dir:
            exe = native_dir / model / "native"
            def sample(mode):
                subprocess.run([exe, model.upper(), mode, grid], cwd=work, check=True,
                               stdout=subprocess.DEVNULL)
                return (work / "samples.txt").read_bytes()

            direct = sample("direct")
            if direct != sample("wrapper"):
                raise ValueError(f"{case}: Fortran direct and public samplers differ")
            fixture.write_bytes(direct)
        else:
            env = {**os.environ, "GRTRANS_WINDOW_MODEL": model.upper(), "GRTRANS_WINDOW_FIXTURE": str(fixture),
                   "GRTRANS_WINDOW_DUMPS": tmp, "GRTRANS_WINDOW_GRID": grid}
            subprocess.run(["cargo", "test", "--locked", "--release", "-p", "grtrans-physics",
                            "--test", "grmhd_window", "--", "--ignored", "--nocapture"],
                           cwd=ROOT, env=env, check=True)
        print(f"{case} OK", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-dir", type=Path, help="regenerate fixtures using MODEL/native binaries")
    parser.add_argument("cases", nargs="*", help="case names, default all")
    args = parser.parse_args()
    for case in args.cases or CASES:
        if case not in CASES:
            parser.error(f"unknown case {case}")
        compare(case, args.native_dir.resolve() if args.native_dir else None)
