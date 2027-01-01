"""All-field cold exclusion at two longitudinal fields of the Dicke-Ising chain.

Bareiss determinants and exact rational matrix inertia control the ground
state and the thermal bands. Temperatures run continuously down to zero.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache, partial
from math import comb, factorial, lcm
from pathlib import Path

from ft_tc_enclosure import I, ONE, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

BETA = F(50, 3)
X_END = F("1.5")
COLD = ("strong_cold", "scale_field", "global_report", "open_trace", "enclosure", "upper_join")


def interval(q):
    q = F(q)
    return q.numerator*ONE/q.denominator


def pair(q):
    return interval(q).pair()


def exponential(q):
    """Single rational argument, retaining the directed 60-place envelope."""
    q = F(q)
    if abs(q) <= 32:
        return interval(q).exp()
    y = exponential(q/2)
    return y*y


@lru_cache(maxsize=20)
def graph(n, invariant, delta):
    """A rational spin model, optionally restricted to translation invariants."""
    demand(3 <= n <= 10, "ring order")
    demand(isinstance(delta, F) and 2000 % delta.denominator == 0, "matrix grid")
    dim = 1 << n
    rotation = lambda s: ((s << 1) % dim) | (s >> (n-1))
    representatives = []
    orbit = [-1]*dim
    for i in range(dim):
        if orbit[i] >= 0:
            continue
        s = i
        while orbit[s] < 0:
            orbit[s] = len(representatives)
            s = rotation(s) if invariant else s
        representatives.append(i)
    data = []
    for i in representatives:
        up = i.bit_count()
        energy = delta*up+F(2, 5)*(i ^ rotation(i)).bit_count()
        flips = [orbit[i ^ (1 << j)] for j in range(n)]
        data.append((energy, up % 2, tuple(flips)))
    return tuple(data)


def matrix(graph_n, x, e):
    """Positive diagonal similarity removes sqrt(x) for every x>0."""
    x, e = F(x), F(e)
    scale = lcm(2000, 2*x.denominator, e.denominator)
    mat = [[0]*len(graph_n) for _ in graph_n]
    for j, (diag, odd, flips) in enumerate(graph_n):
        mat[j][j] = int((diag-e)*scale)
        link = int(x*scale/2) if odd else scale//2
        for k in flips:
            mat[j][k] -= link
    return mat


def bareiss(mat, inertia=False):
    """Integer determinant or negative inertia by leading principal minors."""
    n = len(mat)
    previous, sign, negative = 1, 1, 0
    for i in range(n):
        if not mat[i][i]:
            if inertia:
                raise ArithmeticError("zero principal minor in inertia check")
            j = next((j for j in range(i+1, n) if mat[j][i]), None)
            if j is None:
                return 0
            mat[i], mat[j] = mat[j], mat[i]
            sign = -sign
        row = mat[i]
        pivot = row[i]
        negative += int((pivot < 0) != (previous < 0))
        for k in range(i+1, n):
            target = mat[k]
            c = target[i]
            for j in range(i+1, n):
                target[j] = (pivot*target[j]-c*row[j])//previous
        previous = pivot
    return negative if inertia else sign*previous


def inertia(n, x, e, invariant=False, *, delta):
    demand(x > 0, "positive field at inertia sample")
    return bareiss(matrix(graph(n, invariant, delta), x, e), True)


def polynomial(n, intercept, slope, invariant, *, delta):
    """Determinant polynomial up to one fixed positive integer factor."""
    model = graph(n, invariant, delta)
    intercept, slope = F(intercept), F(slope)
    base = lcm(2000, intercept.denominator, slope.denominator)
    values = []
    # Interpolate at consecutive integers with the same matrix scale.
    for j in range(len(model)+2):
        mat = matrix(model, j, intercept+slope*j)
        multiple = base//lcm(2000, (intercept+slope*j).denominator)
        values.append(bareiss(mat)*multiple**len(model))
    coeff = [0]*(len(model)+1)
    falling = [1]
    for j in range(len(model)+1):
        term, rem = divmod(values[0], factorial(j))
        demand(rem == 0, "integer-valued polynomial coefficient")
        for k, value in enumerate(falling):
            coeff[k] += term*value
        falling = [a-j*b for a, b in zip([0]+falling, falling+[0])]
        values = [b-a for a, b in zip(values, values[1:])]
    demand(values == [0] and any(coeff), "determinant polynomial")
    return coeff


def transformed(coeff, left, right):
    """Clear (1+t)^degree in p((left+right*t)/(1+t))."""
    den = lcm(left.denominator, right.denominator)
    a, b = int(den*left), int(den*right)
    row = [coeff[-1]]
    for k, c in enumerate(coeff[-2::-1], 1):
        u = c*den**k
        row = [u*comb(k, j)+a*v+b*w
               for j, (v, w) in enumerate(zip(row+[0], [0]+row))]
    return row


def exclude_zero(coeff, left, right, depth=0):
    """Subintervals with strictly one-signed Bernstein coefficients."""
    demand(depth < 45, "determinant root or inadequate subdivision")
    x = transformed(coeff, left, right)
    if min(x) > 0 or max(x) < 0:
        return 1, depth
    middle = (left+right)/2
    c, a = exclude_zero(coeff, left, middle, depth+1)
    d, b = exclude_zero(coeff, middle, right, depth+1)
    return c+d, max(a, b)


def certify(n, left, right, intercept, slope, rank, invariant=False, *, delta):
    """No crossing on 0<x in [left,right]. rank is number under threshold."""
    left, right, intercept, slope = map(F, (left, right, intercept, slope))
    demand(0 <= left < right, "range")
    center = (left+right)/2
    count = inertia(n, center, intercept+slope*center, invariant, delta=delta)
    demand(count == rank, f"expected {rank} levels under line, got {count}")
    coeff = polynomial(n, intercept, slope, invariant, delta=delta)
    order = 0
    while coeff[0] == 0:
        coeff.pop(0)
        order += 1
    panels, depth = exclude_zero(coeff, left, right)
    return dict(n=n, invariant=invariant, x=[str(left), str(right)], intercept=str(intercept),
                slope=str(slope), rank=count, dimension=len(graph(n, invariant, delta)),
                origin_order=order, panels=panels, max_depth=depth)


def ground(n, x, digits=25, *, delta):
    """Certified energy bounds on the full lowest eigenvalue, x>0."""
    scale = 10**digits
    l, h = -n*scale, -1
    rank = partial(inertia, n, x, invariant=True, delta=delta)
    demand(rank(-n) == 0 and rank(F(h, scale)) > 0, "initial energy")
    while h-l > 1:
        m = (l+h)//2
        if rank(F(m, scale)):
            h = m
        else:
            l = m
    return F(l, scale), F(h, scale)


def settings(delta):
    """(trial, lower pressure, excluded low/high x, upper auxiliary pressure)."""
    if delta == F(".3985"):
        return F(".06205")**2, F(".20859420725"), F(".00335"), F(".00434"), F(".208594209")
    demand(delta == F(".3995"), "unsupported longitudinal field")
    return F(".001285"), F(".2084201896"), F(".00085"), F(".00185"), F(".20842019115")


def trial(delta, x, m):
    gap = delta+F(4, 5)
    under = partial(inertia, delta=delta)
    lo5, hi5 = ground(5, x, delta=delta)
    lo6, hi6 = ground(6, x, delta=delta)
    spare = lo5-hi6-x*m
    demand(spare > 0, "thermal anchor energy")
    lower5 = [(1, "1.19372"), (2, "1.19592"), (2, "1.19949"), (5, "1.60"), (21, "1.97")]
    upper6 = [(1, "1.19373"), (2, "1.19532"), (2, "1.19851"), (1, "1.20011")]
    if delta == F(".3995"):
        lower5 = [(1, "1.19789"), (2, "1.19863"), (2, "1.19982"), (5, "1.60"), (21, "1.99")]
        upper6 = [(1, "1.19791"), (2, "1.19844"), (2, "1.19951"), (1, "1.20005"), (6, "1.601")]
    count = 1
    for number, threshold in lower5:
        demand(under(5, x, hi5+F(threshold)) <= count, "five-spin excitation floor")
        count += number
    demand(count == 32, "5-spin full trace")
    count = 1
    for number, threshold in upper6:
        count += number
        demand(under(6, x, lo6+F(threshold)) >= count, "six-spin excitation ceiling")
    demand(count in (7, 13), "six-spin low band")
    # Remove e^(-beta*gap) analytically before enclosing a signed difference.
    margins = []
    panels = 64
    for j in range(panels):
        start = BETA+(26-BETA)*j/panels
        end = BETA+(26-BETA)*(j+1)/panels
        beta = I(interval(start).lo, interval(end).hi)
        def band(groups):
            return sum(m*(interval(gap-F(u))*beta).exp() for m, u in groups)
        a, b = band(lower5), band(upper6)
        z = (-interval(gap)*beta).exp()
        q = (-interval(delta)*beta).exp()
        margins.append((b-a-(1+a*z)/(1-q)).lo)
    demand(min(margins) > 0, "finite-temperature anchor trace ratio")
    low_t = exponential(-26*gap)/(26*(1-exponential(-26*delta)))
    demand(low_t.hi < interval(spare).lo, "ultralow temperature margin")
    return dict(x=pair(x), M=pair(m), ground5=[str(lo5), str(hi5)],
                ground6=[str(lo6), str(hi6)], excitation_floor5=lower5, excitation_ceiling6=upper6,
                beta_panels=panels, normalized_margin=fmt(min(margins)),
                low_temperature_cost=low_t.pair(), ground_margin=pair(spare))


def large(delta, edge, m):
    """Use the four-spin upper partition bound uniformly for beta>=50/3."""
    gap = delta+F(4, 5)
    check = partial(certify, delta=delta)
    slabs = [
        (edge, ".0047", "2.85e-11", [(1, "1.1926"), (2, "1.1965"), (1, "1.1985"), (11, "1.57")]),
        (".0047", ".008", "9e-11", [(1, "1.1885"), (2, "1.1950"), (1, "1.1985"), (11, "1.56")]),
        (".008", ".02", "4e-9", [(15, "1.17")]),
        (".02", ".06", "1.5e-7", [(15, "1.1")]),
        (".06", X_END, "1e-6", [(15, ".93")]),
    ]
    if delta == F(".3995"):
        slabs[:1] = [
            (edge, ".0021", "1.8e-11", [(1, "1.1968"), (2, "1.19855"), (1, "1.1995"), (11, "1.586")]),
            (".0021", ".003", "4e-11", [(1, "1.1957"), (2, "1.1982"), (1, "1.1995"), (11, "1.58")]),
            (".003", ".0047", "2e-10", [(1, "1.1935"), (2, "1.1975"), (1, "1.1995"), (11, "1.57")]),
        ]
    out = []
    for a, b, lowest, groups in slabs:
        certs = [check(4, a, b, lowest, -4*m, 0, True)]
        budget = sum(n*exponential(-BETA*F(u)) for n, u in groups)
        cost = interval(BETA*F(lowest))
        margin = cost/(1+cost)-budget+4*exponential(-BETA*gap)
        demand(margin.lo > 0 and sum(n for n, _ in groups) == 15, "thermal exclusion")
        rank = 1
        for n, v in groups:
            demand(F(v)*BETA > 1 and (rank > 4 or F(v) <= gap), "thermal monotonicity")
            certs.append(check(4, a, b, v, -4*m, rank))
            rank += n
        out.append(dict(x=[str(a), str(b)], ground=lowest, bands=groups, margin=margin.pair(),
                        certificates=certs))
    demand(all(F(u["x"][1]) == F(v["x"][0]) for u, v in zip(out, out[1:])), "continuous cover")
    demand(16*m**2*X_END > 1, "norm continuation")
    return out


def small(delta, left, m, c=F("6e-9"), beta=BETA):
    """Transfer compression cancels the entire constant remainder as x -> 0."""
    gap = delta+F(4, 5)
    check = partial(certify, 4, 0, left, delta=delta)
    certs = [check(0, c-4*m, 0, True)]
    parts = [(1, F("1.3")), (2, F(".45")), (1, F(0))]
    rank = 1
    for count, rate in parts:
        certs.append(check(gap, -rate-4*m, rank))
        rank += count
    # The remaining eleven levels start at >=4*delta, and shift by <=4*x/delta.
    demand(4/delta < 11 and delta <= F(".4"), "uniform commutator bound")
    bulk = 4*delta
    losses = [(count, gap, rate) for count, rate in parts]+[(11, bulk, F(11))]
    demand(min(start-(rate+c)*left for count, start, rate in losses) > 0, "thermal monotonicity")
    cost = sum(count*interval(rate)*exponential(-beta*(start-(rate+c)*left))
               for count, start, rate in losses)
    cost += interval(4*m)*exponential(-beta*(bulk-c*left))
    margin = interval(c)-cost
    demand(margin.lo > 0, "zero-field thermal exclusion")
    # Bound Kubo response at x=0 independently via the zero-field probabilities.
    q, z = exponential(-beta*delta), exponential(-beta*gap)
    p = z/((1-q)*(1-q))
    base = interval(1/(4*gap))
    alpha_min = base*(1-3*p)*(1-z)
    alpha = base+p/interval(2*delta)
    demand(0 < alpha_min.lo <= alpha.hi < interval(m).lo, "response below trial")
    return dict(x=pair(left), M=pair(m), beta_min=str(beta), cost=cost.pair(), c=str(c), margin=margin.pair(),
                alpha_min=fmt(alpha_min.lo), alpha_max=fmt(alpha.hi), certificates=certs)


def entropy(delta, edge, m):
    """Cold entropy jump by two temperature secants at the same optimizer."""
    if delta == F(".3985"):
        u, c, probe = map(F, (".013", "7.9e-9", ".2085942095"))
    else:
        u, c, probe = map(F, (".008", "6.55e-9", ".20842019127"))
    beta = BETA/(1+u)
    enclosure = small(delta, edge, probe, c, beta)
    gap = delta+F(4, 5)
    demand(0 < u < 1 and probe > m and beta*gap > 2, "secant parameters")
    q, z = exponential(-beta*delta), exponential(-beta*gap)
    d, A = interval(delta), interval(gap)
    # lambda=1+y, y(1-q+y)=z. Bound |dy/dbeta| and then d²log(lambda)/dbeta².
    dy = (A+d*q/(1-q))/(1-q)
    d2log = (A*A+d*d*q/(1-q)+2*d*q*dy)/(1-q)
    heat_max = interval(beta**2)*z*d2log
    background = interval(u/(2*BETA*(1-u)))*heat_max
    drift = interval(edge*(probe-m)/u)
    return dict(probe=enclosure, u=pair(u), normal_heat_max=fmt(heat_max.hi),
                background=fmt(background.hi), drift=fmt(drift.hi),
                abs_Q_max=fmt((drift+background).hi))


def zero_temperature(delta):
    """T=0, solve for the global maximizer set by 7/8-spin inequalities."""
    if delta == F(".3985"):
        x, m, upper = map(F, (".0038502472", ".208594207267559144", ".208594207267559149"))
    else:
        x, m, upper = map(F, (".0012849484", ".208420189625443645", ".208420189625443649"))
    e7 = ground(7, x, delta=delta)
    e8 = ground(8, x, delta=delta)
    demand(e7[0]-e8[1] > m*x and upper > m, "zero temperature trial")
    left, right = x-F("3e-8"), x+F("3e-8")
    check = partial(certify, delta=delta)
    certs = [check(7, 0, left, 0, -7*m, 0, True),
             check(7, right, X_END, 0, -7*m, 0, True),
             check(7, 0, X_END, 0, -7*upper, 0, True)]
    demand(16*m**2*X_END > 1, "norm continuation at T=0")
    pressure = I(interval(m).lo, interval(upper).hi)
    return dict(x_trial=pair(x), ground7=[str(x) for x in e7], ground8=[str(x) for x in e8],
                margin=pair(e7[0]-e8[1]-m*x), x=[pair(left)[0], pair(right)[1]],
                M=pressure.pair(), g=(1/(4*pressure.sqrt())).pair(),
                P=[pair(m*left)[0], pair(upper*right)[1]], Q="0", certificates=certs)


def case(label, reference):
    delta = F(label)
    x, m, left, edge, upper = settings(delta)
    demand(0 < left < x < edge < X_END and 0 < m < upper, "cold bracket")
    anchor = trial(delta, x, m)
    near = small(delta, left, m)
    far = large(delta, edge, m)
    cap = small(delta, edge, upper)
    secant = entropy(delta, edge, m)
    zero = zero_temperature(delta)
    pressure = I(interval(m).lo, interval(upper).hi)
    fields = I(interval(left).lo, interval(edge).hi)
    values = dict(M=pressure.pair(), x=fields.pair(), g=(1/(4*pressure.sqrt())).pair(),
                  P=(pressure*fields).pair(), abs_Q=["0", secant["abs_Q_max"]],
                  alpha=[near["alpha_min"], near["alpha_max"]])
    for name in ("M", "x", "g", "P"):
        a, b = map(F, values[name])
        l, r = map(F, zero[name])
        demand(a < l < r < b, "T=0 check "+name)
    for name in ("M", "P", "Q"):
        key = "abs_Q" if name == "Q" else name
        demand(F(values[key][1]) < F(reference[name][0]), "T=0.125 comparison "+name)
    return dict(delta=label, values=values, zero=zero, trial=anchor, small=near, large=far,
                cap=cap, secant=secant)


def compute(reference):
    path = reference.resolve()
    data = verified(path)
    demand(data["passed"] and F(data["T"]) == F(".125"), "reference temperature")
    rows = {r["delta"]: r["values"] for r in data["cases"]}
    return dict(**provenance(COLD, [path]), passed=True, T=["0", "0.06"],
                cases=[case(s, rows[s]) for s in ("0.3985", "0.3995")],
                scope="all global onset optimizers, no uniqueness or sign of Q for positive T",
                command="ft_tc_strong_cold.py --reference <slice_refined.json> --output <cold.json>")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    opts = parser.parse_args()
    write(opts.output, compute(opts.reference))
