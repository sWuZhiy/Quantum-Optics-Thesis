"""Independent numerical audit of the FT-TC Schur ingredients at five fields.

Diagonalize neither the transfer operator nor a power-sum recurrence. At each
site choose whether the transverse field is switched on. Inclusion-exclusion
of the dense matrix exponentials retains paths moving at every required site.
The Decimal repeat is a precision diagnostic, not an interval proof.
"""
import argparse
from decimal import Decimal as D, localcontext
import hashlib
from itertools import product
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_global import I, S, ingredients, scaled, schur


ROOT = Path(__file__).resolve().parents[2]
J = D("-0.2")
DEGREE = 40
SQUARINGS = 6
SETTINGS = ((110, 82), (126, 94))  # decimal precision, matrix Taylor degree
CASES = (
    ("0.2575", "0.213", "0.016745721", "1.35", "0.65"),
    ("0.12559936", "0.40026", "0.003880643", "2", "1"),
    ("0.100", "0.4001", "0.42", "2", "1"),
    ("0.100", "0.4001", "0.6", "2", "1"),
    ("0.100", "0.4001", "1.25", "2", "1"),
)
ENTRIES = ((0, 0, "--"), (0, 1, "-+"), (1, 1, "++"))


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def trace(beta, delta, h, n, mask, order, ends=None):
    """Trace exp(-beta H), H = J sum zz + delta/2 sum z + h/2 sum_active x.

    A periodic two-site ring has two bonds. Fixed ends each carry half of
    a longitudinal field. Bit zero refers to the final site of a tuple.
    """
    dim = 1 << n
    mat = [[D(0)]*dim for _ in range(dim)]
    scale = -beta/(1 << SQUARINGS)
    for i, spins in enumerate(product((-1, 1), repeat=n)):
        energy = delta*sum(spins)/2 + J*sum(a*b for a, b in zip(spins, spins[1:]))
        if ends is None:
            energy += J*spins[0]*spins[-1]
        else:
            left, right = ends
            energy += J*(left*spins[0] + right*spins[-1]) + delta*(left+right)/4
        mat[i][i] = scale*energy
        for bit in range(n):
            if mask & (1 << bit):
                mat[i][i ^ (1 << bit)] = scale*h/2
    value = [[D(i == j) for j in range(dim)] for i in range(dim)]
    for k in range(order, 0, -1):
        value = [[v/k + int(i == j) for j, v in enumerate(row)]
                 for i, row in enumerate(multiply(mat, value))]
    for _ in range(SQUARINGS):
        value = multiply(value, value)
    return sum(value[i][i] for i in range(dim))


def direct(case, precision, order):
    """Use a two-state divided difference for -beta*a2 and dense traces for M."""
    with localcontext() as ctx:
        ctx.prec = precision
        t, d, h, q, c = map(D, case)
        beta, x = 1/t, h*h
        u = (-beta*(J-d/2)).exp()
        v = (-beta*(J+d/2)).exp()
        w = (beta*J).exp()
        lam = (u+v+((u-v)**2+4*w*w).sqrt())/2
        ratio = w/(lam-v)  # Perron vector proportional to (1, ratio).

        def one(left, right):
            # [x] M_1, using the exact single-spin exponential at fixed ends.
            mean = d*(left+right)/4
            half_gap = J*(left+right) + d/2
            e1, e2 = mean-half_gap, mean+half_gap
            weight = (-beta*e1).exp()
            if e2 != e1:
                weight = (weight-(-beta*e2).exp())/(beta*(e2-e1))
            return beta*beta*weight/(4*lam*lam)

        z = (one(-1, -1)+2*ratio*one(-1, 1)+ratio**2*one(1, 1))/(1+ratio**2)
        ell = (z*x).exp()

        def moving(n, ends=None):
            # A path with support smaller than all n sites cancels exactly
            # in the alternating sum in exact arithmetic.
            value = sum((-1)**(n-mask.bit_count())*trace(beta, d, h, n, mask, order, ends)
                        for mask in range(1 << n))
            return value/lam**(n+int(ends is not None))

        xv = moving(2)/x
        ring = ell**3 - trace(beta, d, h, 3, 7, order)/lam**3
        W = 2*q*ell - x*q*q - xv
        theta = c*x
        out = dict(a=z/beta, L=ell, xv=xv, ring=ring, W=W, shift=ell-theta)
        g = []
        for (i, j, key), entry in zip(ENTRIES, (u, w, v), strict=True):
            ends = (2*i-1, 2*j-1)
            a = entry/lam
            b, e, f = (moving(n, ends) for n in (1, 2, 3))
            for n, val in enumerate((a, b, e, f)):
                out[f"M{n}_{key}"] = val
            base = (ell-theta)**2*(ell*int(i == j)-a) - (ell-2*theta)*b - e
            g.append(W*base - 2*q*(f-2*theta*e+theta**2*b))
        out["trace"] = g[0]+g[2]
        out["det"] = g[0]*g[2]-g[1]**2
        return out


def enclosures(case):
    t, d, h, q, c = (I(scaled(v)) for v in case)
    x = h*h
    row = ingredients(t, d, DEGREE)
    # Keep all coefficients regardless of the sign of the quartic.
    checks = schur(row, q, c, "outside")
    out = {"a": row["a"]}
    out.update({k: row[k].interval(x) for k in ("L", "xv", "ring")})
    out.update({k: v.interval(x) for k, v in checks.items()})
    for i, j, key in ENTRIES:
        for n, mat in enumerate(row["m"]):
            out[f"M{n}_{key}"] = mat[i][j].interval(x)
    return out


def audit(case):
    bounds = enclosures(case)
    first, repeat = (direct(case, *args) for args in SETTINGS)
    if len(bounds) != 20 or not bounds.keys() == first.keys() == repeat.keys():
        raise ArithmeticError("incomplete independent check")
    checks = {}
    with localcontext() as ctx:
        ctx.prec = 150
        for key, val in first.items():
            interval = bounds[key]
            lo, hi = D(interval.lo)/S, D(interval.hi)/S
            other = repeat[key]
            if not (lo <= val <= hi and lo <= other <= hi):
                raise ArithmeticError(f"outside enclosure: {case}, {key}, {val}, {other}, {lo}, {hi}")
            checks[key] = dict(interval=interval.pair(), direct=str(val), repeat=str(other),
                               absolute_repeat_difference=str(abs(val-other)),
                               absolute_midpoint_difference=str(abs(other-(hi+lo)/2)),
                               nearest_edge_distance=str(min(other-lo, hi-other)))
    return dict(zip(("T", "delta", "h", "q", "c"), case, strict=True), checks=checks)


def source_hashes():
    names = ("direct_audit", "global", "open_trace", "enclosure", "sextic_box")
    files = [Path(__file__).resolve().with_name(f"ft_tc_{s}.py") for s in names]
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files}


def evaluate():
    hashes = source_hashes()
    base = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    rows = [audit(case) for case in CASES]
    if hashes != source_hashes():
        raise ArithmeticError("audit source changed")
    return dict(seed=None, J=str(J), omega="1", python=platform.python_version(),
                sha256=hashes, base=base, scale=str(S), degree=DEGREE,
                matrix_squarings=SQUARINGS,
                direct_settings=[dict(precision=p, matrix_order=m) for p, m in SETTINGS],
                method="dense matrix exponential and support inclusion-exclusion",
                scope="pointwise numerical cross-check only",
                passed=sum(len(row["checks"]) for row in rows), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    path = parser.parse_args().output
    if path.exists():
        raise FileExistsError(path)
    report = evaluate()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"{report['passed']} checks passed at {len(report['rows'])} fields")
