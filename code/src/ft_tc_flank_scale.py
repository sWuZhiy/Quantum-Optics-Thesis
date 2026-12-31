"""Estimate the positive-D flank available at a weak first-order onset.

Sixth-order planning diagnostic only. This is not a full-field classification.
Use h=4g phi, omega=1, J=-.2 and the spin-chain coefficients in powers of h.
"""
import argparse
import json
import math
from pathlib import Path
import platform
import subprocess

import numpy as np

from ft_tc_main_slice import sha256
from ft_tc_sextic_infinite import infinite_coefficients


ROOT = Path(__file__).resolve().parents[2]
PEAK = ROOT/"results/runs/2026-12-22-ft-tc-quartic-mechanism/mechanism.json"


def flank(a2, a4, a6, offset=None):
    """Return the coexistence and lower spinodal scales, optionally at g6+offset."""
    if not (a2 < 0 and a4 < 0 and a6 > 0):
        raise ValueError("requires a weak first-order sextic polynomial")
    b, v = -a4, a6
    rc, rs = b*b/(4*v), b*b/(3*v)
    gc, gs = (1/(4*math.sqrt(r-a2)) for r in (rc, rs))
    out = dict(g6=gc, g_spinodal=gs, h_spinodal=math.sqrt(b/(3*v)),
               D_sup=b**3/(27*v*v))
    if offset is not None:
        if not gs < gc+offset < gc:
            raise ValueError("offset outside metastability range")
        r = a2 + 1/(16*(gc+offset)**2)
        x = (b+math.sqrt(b*b-3*v*r))/(3*v)
        out.update(offset=offset, h=math.sqrt(x), D6=x*x*(b-2*v*x))
    return out


def estimate(t, d, gate, off=None):
    coeff = infinite_coefficients(t, -.2, d)
    a = {k: coeff[k] for k in ("a2", "a4", "a6")}
    row = flank(**a, offset=off)
    return dict(T=t, delta=d, **a, **row, above_floor_gate=row["D_sup"] > gate)


def evaluate():
    peak = json.loads(PEAK.read_text(encoding="utf-8"))["peak_checks"][-1]
    inputs = [PEAK]
    candidates = []
    gate = 1e-11
    for name in ("T255-D175", "T255-D252", "T257-D225"):
        path = ROOT/"code/configs"/f"ft-tc-width-{name}.json"
        cfg = json.loads(path.read_text(encoding="utf-8"))
        if (cfg["J"], cfg["omega"], cfg["diagnostic_floor_D"], cfg["min_ratio"]) != (-.2, 1., 1e-12, 10):
            raise ValueError("wrong model or diagnostic gate")
        case, = cfg["cases"]
        off, = [x for x in case["probes"] if x < 0]
        candidates.append(estimate(case["T"], cfg["Delta"], gate, off))
        inputs.append(path)
    profile = [estimate(t, peak["delta"], gate)
               for t in (.255, .256, .257, .2572, .2573, .2574)]
    src = Path(__file__).resolve()
    return dict(seed=None, J=-.2, omega=1, gate=gate, python=platform.python_version(),
                numpy=np.__version__, peak_T=peak["T"], fixed_delta_profile=profile,
                configured_flanks=candidates,
                base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                inputs={p.relative_to(ROOT).as_posix(): sha256(p) for p in inputs},
                source={p.name: sha256(p) for p in (src, src.with_name("ft_tc_sextic_infinite.py"),
                                                   src.with_name("ft_tc_landau_paths.py"))})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    report = evaluate()
    with out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
