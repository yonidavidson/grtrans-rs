"""Regenerate the public Kerr diagnostic fixtures against built upstream c76cb11."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parent / "fixtures"


def apply(source, patch, output):
    with (HERE / patch).open() as stream:
        subprocess.run(["patch", "-s", "-o", output, source], stdin=stream, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", required=True, type=Path,
                        help="directory containing the original sources, modules and objects")
    parser.add_argument("--output", type=Path, default=FIXTURES / "fortran")
    args = parser.parse_args()
    upstream = args.upstream.resolve()
    deck = (FIXTURES / "thindisk/inputs.in").read_text()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        archive = work / "compiled.a"
        subprocess.run(["ar", "rcs", archive, *sorted(upstream.glob("*.o"))], check=True)
        surface = work / "surface.f90"
        apply(upstream / "test_kerr.f90", "test-kerr-signature.patch", surface)
        volume = work / "volume.f90"
        apply(surface, "test-kerr-volume.patch", volume)
        for source, n in [(surface, 1), (volume, 16)]:
            run = work / source.stem
            run.mkdir()
            inputs = deck if n == 1 else deck.replace("standard=2,", "standard=1,").replace(
                "nn=100,100,1,", "nn=100,100,16,")
            (run / "inputs.in").write_text(inputs)
            binary = run / "test_kerr"
            subprocess.run([os.environ.get("FC", "gfortran"), "-fopenmp", f"-I{upstream}",
                            source, archive, "-o", binary], check=True)
            subprocess.run([binary], cwd=run, check=True, stdout=subprocess.DEVNULL)
            rows = [line.split() for name in ("test_kerr.out", "unit_test_kerr.out")
                    for line in (run / name).read_text().splitlines()]
            if [len(row) for row in rows] != [7] + [n]*36 + [5] or int(rows[0][-1]) != n:
                raise ValueError(f"unexpected field dimensions in {source.stem}")
            fixture = args.output / f"public_kerr_{source.stem}.txt"
            fixture.write_text("".join(" ".join(row) + "\n" for row in rows))


if __name__ == "__main__":
    main()
