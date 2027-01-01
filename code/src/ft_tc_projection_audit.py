"""Independent periodic-trace audit of FT-TC critical projections.

No imports from the FT-TC solvers. Decimal residue integration and short
periodic spectra recover exact Taylor coefficients of the infinite chain
up to roundoff. Roots and drift estimates are numerical diagnostics only.
"""
import argparse
from collections import Counter
from decimal import Decimal as D, getcontext, localcontext
from functools import lru_cache
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import platform
import subprocess

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "results/runs"
CERT = RUNS / "2027-01-01-ft-tc-enclosure/certificate.json"
SUMMARY = RUNS / "2027-01-01-ft-tc-global/summary.json"
CORRECTION = RUNS / "2027-01-01-ft-tc-global/correction.json"
ONE, ZERO, J = D(1), D(0), D("-0.2")
PRECISIONS = (114, 146)
DISTANCES = ("1e-6", "1e-10", "1e-14", "1e-18")


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


@lru_cache(None)
def closed_walks(n, flips):
    """Multiplicity by energy multiset before the final return to the start."""
    require(n >= 3 and flips in (2, 4, 6), "ring or order")
    labels = []
    for state in range(1 << n):
        z = [2*((state >> i) & 1)-1 for i in range(n)]
        labels.append((sum(z[i-1]*z[i] for i in range(n)), sum(z)))
    groups = Counter()
    for start in range(1 << n):
        def visit(state, nodes):
            remaining = flips-len(nodes)
            if remaining == 0:
                if state == start:
                    groups[tuple(sorted(nodes))] += 1
                return
            if (state ^ start).bit_count() <= remaining:
                extended = nodes+(labels[state],)
                for j in range(n):
                    visit(state ^ (1 << j), extended)
        visit(start, ())
    return tuple(groups.items())


def residue(beta, energies, boltzmann):
    """Inverse Laplace transform of product 1/(p+E) at time beta."""
    counts = Counter(energies)
    total = ZERO
    for a, mult in counts.items():
        # At p=-a the residue uses degree mult-1 of the analytic factor.
        coeff = [ONE]
        for j in range(1, mult):
            coeff.append(coeff[-1]*beta/j)
        for b, other in counts.items():
            if a == b:
                continue
            inverse = ONE/(b-a)
            factor = [inverse**other]
            for j in range(1, mult):
                factor.append(-factor[-1]*inverse*(other+j-1)/j)
            coeff = [sum(coeff[i]*factor[j-i] for i in range(j+1)) for j in range(mult)]
        total += boltzmann[a]*coeff[-1]
    return total


def trace_coefficient(n, k, beta, delta):
    """Coefficient [h^(2k)] Z_n after using the cyclic trace identity."""
    groups = closed_walks(n, 2*k)
    energies = {node: J*node[0]+delta*node[1]/2
                for labels, _ in groups for node in labels}
    weights = {e: (-beta*e).exp() for e in set(energies.values())}
    acc = sum(count*residue(beta, tuple(energies[z] for z in labels), weights)
              for labels, count in groups)
    return beta*acc/(2*k*4**k)


def known(n, coeff):
    """Contribution of already known orders to [x^k] lambda(x)^n/n."""
    k = len(coeff)
    base = coeff[0]
    if k == 1:
        return ZERO
    value = comb(n, 2)*base**(n-2)*coeff[1]**2
    if k == 3:
        value = (n*(n-1)*base**(n-2)*coeff[1]*coeff[2]
                 + comb(n, 3)*base**(n-3)*coeff[1]**3)
    return value/n


def response(temp, delta, n=3, degree=2):
    """Unmix the two nonzero zero-field eigenvalues from rings n and n+1."""
    require(temp > 0 and 2 <= degree <= 3 and n > degree, "insufficient ring length")
    beta = ONE/temp
    u = (-beta*(J-delta/2)).exp()
    v = (-beta*(J+delta/2)).exp()
    gap = ((u-v)**2+4*(2*beta*J).exp()).sqrt()
    norm = (u+v+gap)/2
    rho = (u+v-gap)/(2*norm)
    plus, minus = [ONE], [rho]
    for k in range(1, degree+1):
        def rhs(m):
            total = trace_coefficient(m, k, beta, delta)/(m*norm**m)
            return total-known(m, plus)-known(m, minus)
        small, large = rhs(n), rhs(n+1)
        plus.append((large-rho*small)/(1-rho))
        minus.append((small-large)/(rho**(n-1)*(1-rho)))
    p, q = plus[1:3]
    values = dict(a2=-temp*p, a4=-temp*(q-p*p/2), g_local=ONE/(4*(temp*p).sqrt()))
    if degree == 3:
        values["a6"] = -temp*(plus[3]-p*q+p**3/3)
    return values


def projection(label, x, y):
    """x is the tangent coordinate, y the outward normal coordinate."""
    t, d = (y, x) if label == "peak" else (x, y)
    return response(t, d)["a4"]


def tolerance():
    return D(10)**(-(getcontext().prec//2+4))


def zero(f, left, right):
    """Locate a sign change using bisection followed by the secant method."""
    a, b = f(left), f(right)
    require(a*b < 0, "unbracketed root")
    for _ in range(16):
        mid = (left+right)/2
        z = f(mid)
        if not z:
            return mid
        if z*a < 0:
            right, b = mid, z
        else:
            left, a = mid, z
    for _ in range(25):
        trial = right-b*(right-left)/(b-a)
        z = f(trial)
        if not z or (abs(trial-right) < tolerance() and abs(z) < tolerance()):
            return trial
        left, a, right, b = right, b, trial, z
    raise ArithmeticError("secant did not converge")


def fold(label):
    """Solve F=F_x=0 with finite differences, starting from coarse coordinates."""
    x, y = ((D(".213"), D(".2575")) if label == "peak" else (D(".1256"), D(".40026")))
    h = D(10)**(-(getcontext().prec//4))
    for _ in range(10):
        def f(i, j):
            return projection(label, x+i*h, y+j*h)
        val, up, down = f(0, 0), f(1, 0), f(-1, 0)
        fx = (up-down)/(2*h)
        fy = (f(0, 1)-f(0, -1))/(2*h)
        fxx = (up+down-2*val)/(h*h)
        fxy = (f(1, 1)-f(1, -1)-f(-1, 1)+f(-1, -1))/(4*h*h)
        det = fx*fxy-fy*fxx
        dx, dy = (fy*fx-fxy*val)/det, (fxx*val-fx*fx)/det
        if max(abs(dx), abs(dy), abs(val), abs(fx)) < tolerance():
            require(fy > 0 and fxx > 0, "unexpected fold orientation")
            return x, y, 2*(2*fy/fxx).sqrt(), h, val, fx
        x, y = x+dx, y+dy
    raise ArithmeticError("Newton did not converge")


def within(val, bounds):
    lo, hi = map(D, bounds)
    require(lo <= val <= hi, f"{val} outside {bounds}")


def verify_state(t, d, ref):
    other = response(t, d, 4, 3)
    main = response(t, d)
    drift = max(abs(v-other[k]) for k,v in main.items())
    require(drift < tolerance() and abs(other["a4"]) < tolerance(), "ring mismatch")
    require(other["a6"] > 0, "nonpositive sextic")
    for k in ("a2", "a4", "a6", "g_local"):
        within(other[k], ref[k])
    return {**other, "ring_difference": drift}


def fold_audit(label, ref, coeff, cert):
    x, y, c, h, val, fx = fold(label)
    t,d = (y,x) if label == "peak" else (x,y)
    within(t, ref["T"])
    within(d, ref["delta"])
    within(c, coeff["C"])
    state = verify_state(t, d, cert["local"])
    within(state["g_local"], ref["g_local"])
    sequence = []
    for distance in DISTANCES:
        s = D(distance)
        offset = c*s.sqrt()
        def f(z):
            return projection(label,z,y-s)
        lo, hi = zero(f,x-offset,x), zero(f,x,x+offset)
        sequence.append(dict(s=s, lo=lo, hi=hi, K=((hi-lo)/offset-1)/s,
                             midpoint_drift=((hi+lo)/2-x)/s))
    last, prev = sequence[-1], sequence[-2]
    extrapolated = {}
    for key in ("K","midpoint_drift"):
        value = last[key]+(last[key]-prev[key])*last["s"]/(prev["s"]-last["s"])
        require(abs(last[key]-prev[key]) < abs(sequence[1][key]-sequence[0][key]),
                "no stabilization")
        within(value, coeff[key])
        extrapolated[key] = value
    return dict(T=t, delta=d, C=c, step=h, residual=val, partial=fx,
                local=state, estimates=sequence, **extrapolated)


def sections(cert, widths):
    rows = []
    for family in ("verticals", "lines", "pocket", "low"):
        for line in cert[family]:
            axis = line["variable"]
            fixed = "delta" if axis == "T" else "T"
            value = D(line[fixed])
            def coordinates(x):
                return (x, value) if axis == "T" else (value, x)
            def f(x):
                return response(*coordinates(x))["a4"]
            left, right = map(D, line["span"])
            pivot = {"lines": D(".213"), "pocket": D(".12559936")}.get(family, (left+right)/2)
            probes = [left, pivot, right]
            signs = [f(x) for x in probes]
            require(signs[0]*line["left"] > 0 and signs[-1]*line["right"] > 0, "end sign")
            # Seek roots using only the full section and a coarse split point.
            # Compare against the archived isolation brackets after solving.
            found = []
            for j in range(2):
                if signs[j]*signs[j+1] < 0:
                    found.append((zero(f, probes[j], probes[j+1]), 1 if signs[j] < 0 else -1))
            roots = []
            for (x,direction), ref in zip(found,line["roots"],strict=True):
                within(x,ref["bracket"])
                require(direction == ref["orientation"], "root direction")
                fl, fr = map(f,map(D,ref["bracket"]))
                require(fl*direction < 0 < fr*direction, "archived bracket sign")
                state = verify_state(*coordinates(x),ref["local"])
                roots.append(dict(value=x, direction=direction, bracket_responses=[fl,fr], **state))
            item = dict(family=family, axis=axis, fixed=value, probes=probes, values=signs, roots=roots)
            if len(roots)==2:
                target, = [r for r in widths if fixed in r and D(r[fixed])==value]
                left, right = [r["value"] for r in roots]
                item["width"] = right-left
                within(item["width"],target["width"])
                within(left,target["left"])
                within(right,target["right"])
            rows.append(item)
    require(len(rows)==22 and sum(len(r["roots"]) for r in rows)==27 and
            sum("width" in r for r in rows)==len(widths)==11, "section count")
    return rows


def trial(precision, cert, summary, correction):
    with localcontext() as ctx:
        ctx.prec = precision
        records = sections(cert,summary["widths"])
        folds = {key:fold_audit(key,summary["folds"][key],correction[key],cert["folds"][key])
                 for key in ("peak", "touch")}
        return dict(precision=precision, tolerance=tolerance(), folds=folds, sections=records)


def convergence(a,b):
    def states(d):
        return [r for row in d["sections"] for r in row["roots"]]
    def gap(pairs):
        return max(abs(x-y) for x,y in pairs)
    with localcontext() as ctx:
        ctx.prec = max(PRECISIONS)
        comparisons = {
            "root_or_coefficient": gap((x[k],y[k]) for x,y in zip(states(a),states(b),strict=True)
                                       for k in ("value","a2","a4","a6","g_local")),
            "width": gap((x["width"],y["width"])
                         for x,y in zip(a["sections"],b["sections"],strict=True) if "width" in x),
            "fold": gap((a["folds"][tag][key],b["folds"][tag][key])
                        for tag in ("peak","touch") for key in ("T","delta","C","K","midpoint_drift")),
        }
        require(max(comparisons.values()) < D("1e-30"), "insufficient precision agreement")
        return comparisons


def audit():
    paths = [Path(__file__).resolve(), CERT, SUMMARY, CORRECTION]
    def hashes():
        return {p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in paths}
    before = hashes()
    cert, summary, correction = [json.loads(p.read_bytes()) for p in paths[1:]]
    results = [trial(p,cert,summary,correction) for p in PRECISIONS]
    repeat = convergence(*results)
    require(before == hashes(), "input changed")
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes=before, seed=None, python=platform.python_version(), J=J, omega=ONE,
                method="periodic traces, cyclic walks and inverse Laplace residues",
                scope="numerical projection cross-check, no interval or finite-field claim",
                precision_differences=repeat, results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output
    if output.exists():
        raise FileExistsError(output)
    record = audit()
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(record,stream,indent=2,default=str,allow_nan=False)
        stream.write("\n")
    print(record["precision_differences"])
