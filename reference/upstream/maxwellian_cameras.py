"""Regenerate polarized POWERLAW images for namelist-selected Maxwellian weights."""
import argparse
from pathlib import Path

from powerlaw_heating_camera import pixel_rows, run_camera


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grtrans", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    template = Path(__file__).with_name("powerlaw_heating.in").read_text()
    rows = []
    for name in ("MAXJUTT", "MAXCOMP"):
        for nweights in (2, 4, 6):
            deck = (template.replace("'POLSYNCHTH'", repr(name))
                    .replace("delta=1.0,", "delta=2.0,")
                    .replace("nweights=1,", f"nweights={nweights},"))
            values = run_camera(args.grtrans.resolve(), deck)
            rows.append(f"# {name} {nweights}\n")
            rows.extend(pixel_rows(values))
    args.output.write_text("".join(rows))


if __name__ == "__main__":
    main()
