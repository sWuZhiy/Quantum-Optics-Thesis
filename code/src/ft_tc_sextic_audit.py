"""Replay the 54 archived transfer-slice coefficients and separate controls.

Only one reviewed historical solver blob can be replayed.  Neither the revision
nor the solver path is a command-line option.  The independent reference uses
the decimal inputs at J=-1/5, including at rounded candidate coordinates.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path, PurePosixPath
import platform
import subprocess

import numpy as np

from ft_tc_enclosure import I, S, fmt, scaled
from ft_tc_sextic_box import sextic_box
from ft_tc_sextic_infinite import infinite_coefficients


ROOT = Path(__file__).resolve().parents[2]
BASE = "0f46d8dcd5e9c1b3ca143fb20179dd6f632e2f4a"
SOLVER = "ft_tc_sextic_infinite.py"
HELPER = "ft_tc_landau_paths.py"
PINS = {
    SOLVER: "d73cf30a19a701b0b44c5c2d06ebfdbfcab98cfc602b1570693bfc14ca15387c",
    HELPER: "7015a7db748e124942a34e9a50631d39f9a2bab73d197b559b915eb5b9970b8e",
}
KEYS = ("a2", "a4", "a6")
CONTROLS = (
    ("zero_field", 0.25, 0.0),
    ("main_candidate", 0.257263616274686, 0.2),
    ("tangency", 0.1255993638499699, 0.4002585148267264),
    ("arch_peak", 0.2574741180995879, 0.21300378327716912),
)


def digest(data):
    return sha256(data).hexdigest()


def git(*args, data=None):
    return subprocess.check_output(["git", "--no-replace-objects", *args],
                                   cwd=ROOT, input=data)


def blobs(paths):
    """Read binary blobs without checkout or line-ending conversion."""
    request = "".join(f"{BASE}:{p}\n" for p in paths).encode()
    stream = BytesIO(git("cat-file", "--batch", data=request))
    for path in paths:
        header = stream.readline().split()
        if len(header) != 3 or header[1] != b"blob":
            raise RuntimeError(f"missing historical blob: {path}")
        raw = stream.read(int(header[2]))
        if stream.read(1) != b"\n":
            raise RuntimeError(f"truncated historical blob: {path}")
        yield path, raw


def line_hashes(raw):
    """Allow worker hashes of the same text with either LF or CRLF."""
    lf = raw.replace(b"\r\n", b"\n")
    return {digest(lf), digest(lf.replace(b"\n", b"\r\n"))}


def pinned_solver():
    files = {PurePosixPath(path).name: raw
             for path, raw in blobs([f"code/src/{name}" for name in PINS])}
    if {name: digest(raw) for name, raw in files.items()} != PINS:
        raise RuntimeError("refusing historical code outside the reviewed SHA-256 pins")
    if PINS[HELPER] not in line_hashes((ROOT / "code/src" / HELPER).read_bytes()):
        raise RuntimeError("the local divided-difference helper has changed")
    scope = {"__name__": "_ft_tc_sextic_0f46d8d"}
    # Only the exact pinned solver is executable. Run JSON is strictly data.
    exec(compile(files[SOLVER], f"{BASE}:{SOLVER}", "exec"), scope)
    return scope["infinite_coefficients"], {k: line_hashes(v) for k, v in files.items()}


def archive(source_hashes):
    tree = git("ls-tree", "-r", "--name-only", BASE, "--", "results/runs")
    paths = [p for p in tree.decode().splitlines() if p.endswith("/run/status.json")]
    cases, inputs = {}, {}
    for path, raw in blobs(paths):
        status = json.loads(raw)
        source = status["provenance"]["source_sha256"]
        if SOLVER not in source:
            continue
        if status["status"] != "complete" or any(source[k] not in source_hashes[k]
                                                  for k in PINS):
            raise ValueError(f"inconsistent status or solver hash: {path}")
        inputs[path] = digest(raw)
        cfg = status["config"]
        for case in cfg["cases"]:
            name = f"T{case['T']:.6f}.json"
            key = str(PurePosixPath(path).with_name(name))
            if key in cases or cfg["J"] != -0.2:
                raise ValueError(f"duplicate path or wrong J: {key}")
            cases[key] = case["T"], cfg["Delta"], status["sha256"][name]
    if len(inputs) != 35 or len(cases) != 54 or len({v[:2] for v in cases.values()}) != 54:
        raise ValueError("expected 35 status files and 54 distinct archived (T, Delta) pairs")
    points = []
    for path, raw in blobs(cases):
        t, delta, expected = cases[path]
        if expected not in line_hashes(raw):
            raise ValueError(f"input hash mismatch: {path}")
        values = json.loads(raw)["coefficients"]
        if (values["T"], values["Delta"], values["J"]) != (t, delta, -0.2):
            raise ValueError(f"coefficient coordinates disagree with status: {path}")
        inputs[path] = digest(raw)
        points.append((path, t, delta, values))
    return points, inputs


def error_upper(x, ref):
    """Round the worst distance from the exact binary64 value up to 1/S."""
    n, d = x.as_integer_ratio()
    distance = max(abs(n*S - bound*d) for bound in (ref.lo, ref.hi))
    return fmt((distance + d - 1)//d)


def compare(old, name, t, delta, stored=None):
    reference = sextic_box(I(scaled(str(t))), I(scaled(str(delta))))
    values = {"old": old(t, -0.2, delta), "new": infinite_coefficients(t, -0.2, delta)}
    if stored is not None:
        values["stored"] = stored
    row = {"name": name, "T": t, "Delta": delta,
           "reference": {k: reference[k].pair() for k in KEYS}}
    for label, result in values.items():
        row[label] = {k: float(result[k]) for k in KEYS}
        row[label + "_abs_error_upper"] = {
            k: error_upper(row[label][k], reference[k]) for k in KEYS}
    return row


def evaluate():
    old, source_hashes = pinned_solver()
    points, inputs = archive(source_hashes)
    rows = [compare(old, *point) for point in points]
    controls = [compare(old, *point) for point in CONTROLS]
    maxima = {}
    for label in ("stored", "old", "new"):
        key = label + "_abs_error_upper"
        maxima[label] = {k: max((r[key][k] for r in rows), key=scaled) for k in KEYS}
    sources = (Path(__file__).name, SOLVER, HELPER, "ft_tc_enclosure.py", "ft_tc_sextic_box.py")
    return {
        "base_commit": BASE, "historical_source_sha256": PINS,
        "source_sha256": {p: digest((ROOT / "code/src" / p).read_bytes()) for p in sources},
        "input_sha256": inputs, "seed": None, "python": platform.python_version(),
        "numpy": np.__version__, "J": -0.2, "reference_scale": str(S),
        "scope": "Archived transfer-slice points only. Controls excluded from maxima. "
                 "Reference intervals at the stated decimal coordinates, not root enclosures.",
        "archive_max_abs_error_upper": maxima,
        "archive_max_abs_new_minus_stored": {
            k: max(abs(r["new"][k]-r["stored"][k]) for r in rows) for k in KEYS},
        "archive_max_abs_old_minus_stored": {
            k: max(abs(r["old"][k]-r["stored"][k]) for r in rows) for k in KEYS},
        "rows": rows, "controls": controls,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--output", required=True, type=Path)
    out = parser.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    text = json.dumps(report, indent=2, allow_nan=False) + "\n"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
    print(f"{len(report['rows'])} historical points, {len(report['controls'])} controls")
    print(json.dumps(report["archive_max_abs_error_upper"], indent=2))


if __name__ == "__main__":
    main()
