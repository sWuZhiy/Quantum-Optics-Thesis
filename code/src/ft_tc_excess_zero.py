"""Zero-temperature infinite-chain jump from a convergent raising-operator series."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path

from ft_tc_crossing_strip_cold import SOURCES, ground_above, lowest
from ft_tc_enclosure import I, Jet, ONE, ZERO, S, fmt
from ft_tc_global_report import ROOT, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_strong_cold import interval as pt
from ft_tc_upper_join import verified


K, DEPTH = 19, 104
D0, W0, U = map(F, (".389", ".12", ".005"))
X0 = 4*W0**2
EDGE = pt(".8")
POINTS = (".397990", ".397991", ".397992", ".3979925", ".397993", ".3979935",
          ".397994", ".397995", ".397996", ".397997", ".397998", ".397999",
          ".398", ".39795", ".3979", ".39775", ".3975", ".395", ".39")
OLD = ROOT/"results/runs/2027-01-02-ft-tc-review/peaks/baseline.json"


def span(a, b):
    return I(pt(a).lo, pt(b).hi)


def symmetric(x):
    return I(-x.hi, x.hi)


@lru_cache(None)
def sites(m):
    return tuple(i for i in range(m.bit_length()) if m & (1 << i))


def align(m):
    """Translation orbit, representative with leftmost set bit at 0."""
    return m // (m & -m)


@lru_cache(None)
def join(a, b, edge):
    """Relative placements about a marked site or oriented bond."""
    out = Counter()
    for i in sites(a):
        for j in sites(b):
            offset = i+edge-j
            left, right = a << max(0, -offset), b << max(0, offset)
            if (left & right).bit_count() == 1-edge:
                out[align(left | right)] += 1
    return tuple(out.items())


def coefficients(d, order=K):
    """Return coefficients of p(0,x)/x in x. Input is an interval or a Jet."""
    demand(order > 0 and order % 2 == 1, "order")
    empty = Jet(ZERO) if isinstance(d, Jet) else ZERO
    a = [{}]
    for k in range(1, order+1):
        work = defaultdict(lambda: empty)
        if k == 1:
            work[1] = empty+1
        for m, value in a[-1].items():
            if m != 1:
                for i in sites(m):
                    work[align(m ^ (1 << i))] += value
        for edge in (1, 0):
            cap = order+2-k-edge
            for i in range(1, k-1+edge):
                for m, y in a[i].items():
                    for n, z in a[k-1+edge-i].items():
                        if m.bit_count()+n.bit_count() > cap:
                            continue
                        terms = join(m, n, edge)
                        if terms:
                            v = y*z*EDGE if edge else -y*z
                            for out, count in terms:
                                work[out] += v*count
        a.append({m: w/(d*m.bit_count()+EDGE*((m ^ (m << 1)).bit_count()//2))
                  for m, w in work.items()})
    return [a[k][1]/(1 << (k+1)) for k in range(1, order+1, 2)]


@lru_cache(None)
def majorant():
    """Coefficient norm bounds multiplied by W0**k in units of 1/S."""
    demand((D0, W0, S % 1000) == (F(".389"), F(".12"), 0), "integer units")
    rows = [{}]
    # Numerator scaled by 1000*S**2, denominators by 1000*S.
    for k in range(1, DEPTH+1):
        c = defaultdict(int)
        if k == 1:
            c[1] = 120*S*S
        for s, u in rows[-1].items():
            if s > 1:
                c[s-1] += 120*S*u
        for i in range(1, k):
            for s, u in rows[i].items():
                for t, v in rows[k-i].items():
                    c[s+t] += 800*u*v
                for t, v in rows[k-1-i].items():
                    c[s+t-1] += 120*u*v
        rows.append({s: -(-s*v//((389*s+800)*S)) for s, v in c.items()})
    v = [F(sum(row.values()), S) for row in rows]
    total = sum(v)
    spill = W0*v[-1]+sum(x*y*((F(4, 5) if i+j>DEPTH else 0)+W0)
                           for i, x in enumerate(v) for j, y in enumerate(v)
                           if i+j>=DEPTH)
    slack = D0*U-spill-W0*U-(F(".8")+W0)*(2*total*U+U**2)
    demand(DEPTH > K and DEPTH % 2 == 0 and slack > 0, "series convergence")
    return ([I(row[1]) for row in rows[1::2]],
            dict(W0=str(W0), D0=str(D0), cutoff=DEPTH, tail=str(U),
                 norm=pt(total).pair(), spill=pt(spill).pair(), slack=pt(slack).pair(),
                 singleton=[fmt(row[1]) for row in rows[1::2]]))


@lru_cache(None)
def tail(upper, derivative):
    """Remainder after differentiating R=p/x in x zero, one or two times."""
    singleton = majorant()[0]
    q = I(upper)/pt(X0)
    start, stop = (K+1)//2, len(singleton)
    r = derivative
    demand(0 <= upper and 0 <= r <= 2 and
           (q*(stop+1)).hi < ((stop+1-r)*ONE).lo, "tail weights")
    v = pt(U)*(factorial(stop)//factorial(stop-r))
    for j in range(stop-1, start-1, -1):
        v = v*q+singleton[j]*(factorial(j)//factorial(j-r))
    for _ in range(start-r):
        v *= q
    return symmetric(v/pt(4*W0*X0**r))


def evaluate(c, x, order=0, delta=False):
    demand(x.lo >= 0, "real x")
    v = ZERO
    for j in range(len(c)-1, order-1, -1):
        v = x*v+c[j]*(factorial(j)//factorial(j-order))
    err = tail(x.hi, order)
    return v+(1000*err if delta else err)


def unique(c, edge):
    span_x = span(0, edge)
    curvature = evaluate(c, span_x, 2)
    demand(curvature.hi < 0 and evaluate(c, ZERO, 1).lo > 0
           and evaluate(c, pt(edge), 1).hi < 0, "interior strict concavity")
    # Directed bisections for the two sides of the whole root set.
    bounds = []
    for sign in (1, -1):
        a, b = (0, span_x.hi) if sign == 1 else (span_x.hi, 0)
        for _ in range(52):
            m = (a+b)//2
            if evaluate(c, I(m), 1).sign() == sign:
                a = m
            else:
                b = m
        demand(evaluate(c, I(a), 1).sign() == sign, "root bracket")
        bounds.append(a)
    return I(*bounds), curvature


def pointwise(d):
    edge = F(".007" if F(d)>=F(".3975") else ".03")
    c = coefficients(pt(d))
    x, curvature = unique(c, edge)
    pressure = evaluate(c, x)
    # Two independent periodic ground energies at a rational field.
    probe = F((x.hi+x.lo)*10**10//(2*S), 10**10)
    e5 = lowest(5, F(d), probe)
    e6 = lowest(6, F(d), probe)
    low, high = pt(e5[0]-e6[1]), pt(-e6[0]/6)
    series = evaluate(c, pt(probe))*pt(probe)
    demand(low.hi < series.lo <= series.hi < high.lo, "periodic comparison")
    check = dict(x=str(probe), pressure=series.pair(), ring=[fmt(low.lo), fmt(high.hi)])
    return dict(delta=pt(d).pair(), P0=(x*pressure).pair(), x=x.pair(), check=check,
                M=pressure.pair(), curvature=curvature.pair(),
                coefficients=[u.pair() for u in c])


def continuous(a, b, edge):
    a, b, edge = map(F, (a, b, edge))
    d = span(a, b)
    demand(F(".39") <= a < b <= F(".398"), "domain")
    center = (a+b)/2
    c0 = coefficients(Jet(pt(center), ONE))
    cbox = coefficients(Jet(d, ONE))
    # Taylor enclosures and actual derivative on each field box.
    v = d-pt(center)
    c = [z.v+v*u.d for z, u in zip(c0, cbox)]
    cd = [z.d+v*u.dd for z, u in zip(c0, cbox)]
    x, curvature = unique(c, edge)
    pressure = evaluate(c, x)
    md = evaluate(cd, x, 0, True)
    slope = -evaluate(cd, x, 1, True)/evaluate(c, x, 2)
    first = pressure*slope+x*md
    demand(first.hi < 0, "decreasing jump")
    # Convexity in d gives a lower support for M from a fixed trial x.
    z = pt(F("2.54")*(F(".4")-center))
    demand(0 < z.lo <= z.hi < pt(edge).lo, "fixed trial")
    value = evaluate([e.v for e in c0], z)
    derivative = evaluate([e.d for e in c0], z, 0, True)
    faces = []
    for endpoint in (a, b):
        bound = value+derivative*pt(endpoint-center)
        m = F(bound.lo*10**13//S-1, 10**13)
        demand(m > 0 and m*m*24 > 1, "norm bound")
        blocks = ground_above(endpoint, edge, F("1.5"), F(0), -4*m)
        faces.append(dict(d=str(endpoint), lower=str(m), four_spin=blocks))
    return dict(delta=d.pair(), edge=str(edge), trial=z.pair(), tangent=value.pair(),
                tangent_d=derivative.pair(), far=faces, curvature=curvature.pair(),
                x=x.pair(), M=pressure.pair(), dx=slope.pair(), dM=md.pair(), dP0=first.pair(),
                errors=[tail(pt(edge).hi, j).pair() for j in range(3)])


def run():
    details = majorant()[1]
    focus = continuous(".397990", ".398", ".007")
    print("focus", focus["dP0"], flush=True)
    band = continuous(".3975", ".398", ".01")
    records = []
    for d in POINTS:
        row = pointwise(d)
        print(d, row["P0"], flush=True)
        records.append(row)
    old = verified(OLD)
    demand(old["passed"] and len(old["rows"]) == 3, "legacy input")
    for prior in old["rows"]:
        row, = [v for v in records if v["delta"] == prior["delta"]]
        before = span(*prior["P0"])
        after = span(*row["P0"])
        demand(before.lo < after.lo <= after.hi < before.hi, "legacy containment")
    strips = []
    for k in range(390, 398):
        row = continuous(F(k, 1000), F(k+1, 1000), ".03")
        print(k, row["dP0"], flush=True)
        strips.append(row)
    demand(all(u["delta"][1]==v["delta"][0] for u,v in zip(strips, strips[1:])), "seams")
    return dict(**provenance((*SOURCES, "excess_zero"), [OLD]), passed=True, order=K, rows=records,
                majorant=details, focus=focus, band=band, strips=strips,
                scope="Infinite-chain zero-temperature jump only. Analytic and unique on the stated strip.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    target = cli.parse_args().output
    demand(not target.exists(), "output exists")
    write(target, run())
