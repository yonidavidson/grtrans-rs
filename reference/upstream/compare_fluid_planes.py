"""Compile the public HARM, FFJET and HOTSPOT programs and compare their complete numeric output."""
import argparse
import math
import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILES = {"ffjet": "m87bl09rfp10xi5a998fluidvars.bin", "harm": "dump040"}
# Bounds apply to maximum absolute field difference divided by peak native field.
TOLERANCES = {"ffjet": (2e-6, 2e-6, 1e-5, 0, 5e-6), "harm": (2e-6, 2e-6, 1e-5, 1e-5, 1e-5)}


def values(path):
    data = [float(token) for token in path.read_text().split()]
    if not all(map(math.isfinite, data)):
        raise ValueError(f"nonfinite value in {path}")
    return data


def run_case(model, work, upstream, rust):
    work.mkdir()
    data = ROOT / "reference" / "fixtures" / model / FILES[model]
    (work / data.name).symlink_to(data)
    deck = (f"&ffjet\n dfile='{data.name}'\n/\n" if model == "ffjet"
            else "&harm\n dfile='dump', hfile='dump040', indf=40, nt=1\n/\n")
    (work / f"{model}.in").write_text(deck)
    objects = [f"fluid_model_{model}", "class_four_vector", "kerr", "interpolate",
               "interpolate_aux", "math", "phys_constants"]
    subprocess.run([os.environ.get("FC", "gfortran"), "-fopenmp", f"-I{upstream}",
                    upstream / f"test_{model}.f90", *(upstream / (name + ".o") for name in objects),
                    "-o", work / "native"], check=True)
    subprocess.run([work / "native"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    rust_output = work / "rust"
    rust_output.mkdir()
    subprocess.run([rust, model, f"{model}.in", rust_output], cwd=work, check=True)
    filename = f"test_{model}.out"
    native, port = [values(d / filename) for d in [work, rust_output]]
    n = 128 * 128
    if len(port) != 2 + n*5 or len(native) != len(port) or native[0] != port[0] or native[0] != n:
        raise ValueError(f"wrong plane dimensions in {model}")
    if abs(native[1]-port[1]) > 1e-7:
        raise ValueError(f"spin mismatch in {model}")
    fields = []
    for k, (name, tol) in enumerate(zip(("radius", "height", "density", "pressure", "b_squared"), TOLERANCES[model])):
        subset = slice(2 + k*n, 2 + (k+1)*n)
        field = native[subset]
        err = max(abs(a-b) for a,b in zip(field, port[subset]))
        peak = max(map(abs, field))
        if err > peak * tol:
            raise ValueError(f"{model} {name}: error {err} exceeds {peak*tol}")
        print(f"{model} {name}: peak-scaled maximum error {err/peak if peak else 0:.5g}")
        fields.append(field)
    filename = f"unit_test_{model}.out"
    summary, actual = [values(d / filename) for d in [work, rust_output]]
    limits = (1e-5, .003 if model == "ffjet" else .001, .001)
    if len(summary)!=3 or len(actual)!=3 or any(abs(a-b)>tol*abs(a) for a,b,tol in zip(summary,actual,limits)):
        raise ValueError(f"{model}: mismatched native fluid summary")
    # Corners, a regular stride through the plane and both extrema of each field.
    indices = {0, 127, n-128, n-1, *range(0,n,521)}
    for field in fields:
        indices.update((field.index(min(field)), field.index(max(field))))
    rows = [" ".join([model, "summary", *(format(v,'.17g') for v in summary)])]
    for i in sorted(indices):
        rows.append(" ".join([model, str(i), *(format(f[i],'.17g') for f in fields)]))
    return rows


def run_hotspot(work, upstream, rust):
    work.mkdir()
    # The checked-in public caller predates the photon argument and f64 density.
    with (Path(__file__).parent / "test-hotspot-signature.patch").open() as patch:
        subprocess.run(["patch", "-s", "-o", work / "test_hotspot.f90",
                        upstream / "test_hotspot.f90"], stdin=patch, check=True)
    objects = ["fluid_model_hotspot", "class_four_vector", "kerr", "math", "phys_constants"]
    subprocess.run([os.environ.get("FC", "gfortran"), "-fopenmp", f"-I{upstream}",
                    work / "test_hotspot.f90", *(upstream/(o+".o") for o in objects),
                    "-o", work/"native"], check=True)
    (work / "hotspot.in").write_text("&hotspot\n rspot=.5, r0spot=6, n0spot=10000, bl06=0\n/\n")
    subprocess.run([work/"native"], cwd=work, check=True, stdout=subprocess.DEVNULL)
    rust_output = work / "rust"
    rust_output.mkdir()
    subprocess.run([rust, "hotspot", "hotspot.in", rust_output], cwd=work, check=True)
    native, port = [values(d/"test_hotspot.out") for d in (work, rust_output)]
    if native[:3] != [10, 50, 20] or native[:3]!=port[:3] or len(native)!=31003 or len(port)!=31003:
        raise ValueError("invalid HOTSPOT output shape")
    # Two coordinate arrays, then density, radius and azimuth for each observer time.
    rows=[]
    for k in range(62):
        start=3+500*k
        field=native[start:start+500]
        delta=max(abs(a-b) for a,b in zip(field,port[start:start+500]))
        if delta>2e-6*max(1,max(map(abs,field))):
            raise ValueError(f"HOTSPOT record {k} maximum absolute difference {delta}")
        indices=sorted({0,12,223,499,field.index(max(field)),field.index(min(field))})
        rows.extend(f"{k} {i} {field[i]:.17g}" for i in indices)
    summary, actual = [values(d/"unit_test_hotspot.out") for d in (work,rust_output)]
    if len(summary)!=3 or len(actual)!=3 or max(abs(a-b) for a,b in zip(summary,actual))>1e-7:
        raise ValueError("HOTSPOT summary mismatch")
    rows.append("summary "+" ".join(format(x,".17g") for x in summary))
    print("HOTSPOT maximum absolute difference over 31,000 field samples:",
          max(abs(a-b) for a,b in zip(native[3:],port[3:])))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", required=True, type=Path, help="compiled upstream directory")
    parser.add_argument("--rust", required=True, type=Path, help="compiled fluid_plane example")
    parser.add_argument("--samples", type=Path, help="write the checked-in compact reference")
    parser.add_argument("--hotspot-samples", type=Path, help="write the compact orbit reference")
    args = parser.parse_args()
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for model in FILES:
            rows.extend(run_case(model, Path(tmp)/model, args.upstream.resolve(), args.rust.resolve()))
        hotspot_rows = run_hotspot(Path(tmp)/"hotspot", args.upstream.resolve(), args.rust.resolve())
    if args.hotspot_samples:
        args.hotspot_samples.write_text("\n".join(hotspot_rows)+"\n")
    if args.samples:
        args.samples.write_text("\n".join(rows)+"\n")


if __name__ == "__main__":
    main()
