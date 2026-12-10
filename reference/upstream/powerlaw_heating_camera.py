"""Regenerate the twelve POWERLAW cameras with the pinned Fortran executable."""
import argparse
import os
from pathlib import Path
import re
import struct
import subprocess
from tempfile import TemporaryDirectory


def read_stokes(path):
    with path.open("rb") as stream:
        records = []
        while marker := stream.read(4):
            length, = struct.unpack("<I", marker)
            records.append(stream.read(length))
            if stream.read(4) != marker:
                raise ValueError("inconsistent camera record markers")
    if len(records) != 7 or struct.unpack("<3i", records[0]) != (4, 4, 4):
        raise ValueError("expected one 4×4 camera with four Stokes components")
    return struct.unpack("<64f", records[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grtrans", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    program = args.grtrans.resolve()
    template = Path(__file__).with_name("powerlaw_heating.in").read_text()
    rows = []
    for beta in (0.0001, 0.01, 1.0, 10.0):
        for cutoff in (1.0, 8.0, 15.0):
            deck = re.sub(r"(?m)^ fbeta=.*,$", f" fbeta={beta},", template)
            deck = re.sub(r"(?m)^ gmin=.*,$", f" gmin={cutoff},", deck)
            with TemporaryDirectory() as tmp:
                work = Path(tmp)
                (work / "inputs.in").write_text(deck)
                (work / "files.in").write_text("&files ifile='inputs.in', ofile='jet.dat' /\n")
                subprocess.run([str(program)], cwd=work, check=True,
                               env={**os.environ, "OMP_NUM_THREADS": "1",
                                    "GFORTRAN_CONVERT_UNIT": "little_endian"})
                # Some legacy builds append padding to the 200-character filename.
                camera, = work.glob("jet.dat*")
                values = read_stokes(camera)
            rows.append(f"# fbeta {beta} gmin {cutoff}\n")
            for i in range(0, len(values), 4):
                rows.append(" ".join(f"{x:.17e}" for x in values[i:i+4]) + "\n")
    args.output.write_text("".join(rows))


if __name__ == "__main__":
    main()
