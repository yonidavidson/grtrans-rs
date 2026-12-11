"""Keep the public site's camera benchmarks in sync with the validation table."""
import argparse
import html
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
START, END = "<!-- benchmarks:start -->", "<!-- benchmarks:end -->"


def benchmark_rows():
    readme = (ROOT / "README.md").read_text()
    validation = readme.split("## Validation\n", 1)[1]
    table = validation.split("| Camera case |", 1)[1].split("\n\n", 1)[0].splitlines()[2:]
    result = []
    for source_row in table:
        name, samples, measured, limit = (v.strip() for v in source_row.strip("|").split("|"))
        model = name.split()[0].lower()
        test = f"crates/grtrans/tests/reference_{model}.rs"
        if not (ROOT / test).is_file():
            raise ValueError(f"Missing benchmark source for {name}")
        group = "profile" if name.endswith(("profile", "spectrum")) else "image"
        url = "https://github.com/yonidavidson/grtrans-rs/blob/main/" + test
        cells = "".join(f"<td>{html.escape(v)}</td>" for v in (samples, measured, limit))
        result.append(f'        <tr data-group="{group}"><th scope="row"><a href="{url}">{html.escape(name)} ↗</a></th>{cells}</tr>')
    if not result:
        raise ValueError("Camera results table is empty")
    return "\n".join(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = ROOT / "site/index.html"
    current = path.read_text()
    header, region = current.split(START)
    _, footer = region.split(END)
    output = header + START + "\n" + benchmark_rows() + "\n" + END + footer
    if args.check:
        if output != current:
            raise SystemExit("Site benchmark rows are stale. Run scripts/sync_site_benchmarks.py.")
    else:
        path.write_text(output)
