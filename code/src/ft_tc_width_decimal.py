"""Supplementary high-precision check of the near-zero equality search.

Run separately on each of the four new local-centred scans. The numerical
input is the saved scan, not an assumed location of a change of order.
"""
import argparse
from decimal import localcontext
import json
from pathlib import Path
import platform
import time

from ft_tc_main_slice import sha256
from ft_tc_transfer_precision import check


def select(data, cfg):
    """Union of all near-degenerate grid and refined equality candidates."""
    g = data["g_local"]
    floor = cfg["diagnostic_floor_D"]
    if (data["center"], cfg["omega"], floor) != (g, 1., 1e-12):
        raise ValueError("requires the original local-centred scan")
    active = set()
    for scan in data["scans"].values():
        eq = scan["equal"]
        pts = list(zip(eq["grid"], eq["values"], strict=True))
        pts += [(p["h"], p["value"]) for p in eq["candidates"]]
        for h, geq in pts:
            diff = h*h/16*(1/g**2 - 1/geq**2)
            if diff < -floor:
                raise ValueError("resolved lower candidate must not be discarded")
            if diff <= floor:
                active.add(h)
    if not active or min(active) != cfg["h_floor"]:
        raise ValueError("missing equality floor")
    return sorted(active)


def calculate(folder, out):
    start = time.monotonic()
    status = folder/"run/status.json"
    meta = json.loads(status.read_text(encoding="utf-8"))
    cfg = meta["config"]
    case, = cfg["cases"]
    source = folder/"run"/f"T{case['T']:.6f}.json"
    if (meta["status"] != "complete" or sha256(source) != meta["sha256"][source.name]
            or case["center"] != "local" or out.exists()):
        raise ValueError("wrong source or output exists")
    data = json.loads(source.read_text(encoding="utf-8"))
    fields = [("equality", h, 0) for h in select(data, cfg)]
    with localcontext() as ctx:
        ctx.prec = 45
        row = check(data, cfg, fields)
    report = dict(seed=None, precision=45, tol="1e-20", python=platform.python_version(),
                  input_sha256=sha256(status), source_sha256=sha256(Path(__file__)),
                  solver_sha256=sha256(Path(check.__code__.co_filename)),
                  elapsed_seconds=time.monotonic()-start, case=row)
    with out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    calculate(args.folder, args.output)
