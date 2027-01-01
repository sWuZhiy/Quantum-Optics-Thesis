"""Resolve both peaks and integrate Q dg on shrinking first-order intervals."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_enclosure import I, Jet, fmt, scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_rectangle import transform, derivative, roots
from ft_tc_scale_field import pm, point, box, power, weights, dot, provenance
from ft_tc_scale_fold import high_order
from ft_tc_scale_series import mid, root, inside
from ft_tc_scale_window import D, G
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_bounds import tail, enclose
from ft_tc_upper_join import verified

N = 32
W = point(".0002")
C = point(".1256")
H = point(".6")
PANELS = 128


def midpoint_box(t):
    """Exact real midpoint, rounded outwards even for an odd integer width."""
    return I(t.lo+t.hi)/2


def error_budgets():
    # The T ellipse maps into the old complex beta domain by inversion.
    q = F(".1256")
    b = F(".0002") * (50 + F(1, 50)) / 2
    excursion = b / (q*(q-b))
    demand(C.pair() == point(".1256").pair() and W.pair() == point(".0002").pair()
           and H.pair() == point(".6").pair() and N == 32, "budget convention")
    demand(1/q - excursion > 7 and 1/q + excursion < 9, "complex beta")
    return [[enclose(tail(N, F(50), F(3, 5)/(7*F(".0484")**k), j)
                     / F(".0002")**j) for j in range(3)] for k in (1, 2, 3)]


class Arc:
    """Only the first three coefficients are interpolated, directly in T."""
    def __init__(self, d, cut):
        demand(inside(d, D) and 0 < cut.lo <= cut.hi <= scaled("8e-8"), "domain")
        self.cut = cut
        self.budget = error_budgets()
        samples = []
        for node in roots(N):
            p = sextic_box(C+W*node, d)
            samples.append([-p["a2"], p["a4"], p["a6"]])
        self.polys = []
        for v in zip(*transform(samples)):
            g = derivative(v)
            self.polys.append((v, g, derivative(g)))

    def jets(self, t):
        w = weights((t-C)/W)[:N]
        return [Jet(*(dot(row, w)/power(W, j) + pm(err[j])
                      for j, row in enumerate(poly)))
                for poly, err in zip(self.polys, self.budget, strict=True)]

    def on(self, t):
        """All expressions are conditional on T being between the two roots."""
        a, f, v = self.jets(t)
        midpoint = midpoint_box(t)
        center = self.jets(midpoint)[1]
        f0 = center.v
        step = t-midpoint
        f.v = f0 + step*center.d + I(0, power(I(step.mag()), 2).hi)*f.dd/2
        # Conditional on a first-order onset, F <= 0 and F >= -.046*epsilon.
        f.v = I(max(f.v.lo, (-point(".046")*self.cut/7).lo), min(f.v.hi, 0))
        u = I(0, self.cut.hi)
        rx = lambda z: -f.v-2*v.v*z+pm(H*t*high_order(z, 1))
        rxx = lambda z: -2*v.v+pm(H*t*high_order(z, 2))
        demand(rxx(u).hi < 0 and rx(self.cut).hi < 0, "global confinement")
        x = root(u, rx, rxx)
        m = a.v-x*(f.v+v.v*x)+pm(H*t*high_order(x, 0))
        g = 1/(4*m.sqrt())
        beta = t.inv()
        rt = a.d-x*(f.d+v.d*x)+pm((H+beta)*high_order(x, 0))
        rxt = -f.d-2*v.d*x+pm((H+beta)*high_order(x, 1))
        rtt = a.dd-x*(f.dd+v.dd*x)+pm(2*power(beta, 3)/H*high_order(x, 0))
        demand(rt.lo > 0 and inside(g, G), "heating")
        dx = -rxt/rxx(x)
        dp = dx*m+x*rt
        dq = x*rt+t*(dx*rt+x*(rtt+rxt*dx))
        ds = (rt+t*(rtt+rxt*dx))/m-t*rt*rt/(m*m)
        # The integral is used only for panels fully inside the coexistence
        # arc. Average -F by Taylor's formula, integrating its odd term exactly.
        avg = -f0-f.dd*power(I(t.hi-t.lo), 2)/24
        err = pm(H*t*high_order(x, 1))
        factor = 8*power(g, 3)*t*rt*rt
        integral = factor*I(t.hi-t.lo)*(avg+err)/(2*v.v)
        return dict(g=g, phi=dp, Q=dq, ratio=ds, integral=integral, density=factor*x,
                    jump=(x*m).sqrt(), heat=t*x*rt)


def bracket(evaluate, span, name, tolerance):
    """Exclude monotone tails from either side. No assumed number of peaks."""
    def walk(t, sign):
        z = evaluate(t)[name]*sign
        if z.lo > 0:
            return None
        if t.hi-t.lo <= tolerance or z.hi < 0:
            return t.lo if sign == 1 else t.hi
        m = mid(t).lo
        left, right = I(t.lo, m), I(m, t.hi)
        first, last = (left, right) if sign == 1 else (right, left)
        hit = walk(first, sign)
        return hit if hit is not None else walk(last, sign)

    l, r = (walk(span, s) for s in (1, -1))
    demand(l is not None and r is not None and span.lo < l <= r < span.hi, "peak tails")
    t = I(l, r)
    result = evaluate(t)
    demand(not result[name].sign(), "missing stationary point")
    return t, result["g"]


def measure(arc, low, high, eps):
    core = I(low.hi, high.lo)
    span = I(low.lo, high.hi)
    data = arc.on(span)
    demand(data["ratio"].lo > 0, "heat/jump ratio")
    tol = max(1, eps.lo//10**7)
    seen = {}
    def evaluate(t):
        key = t.lo, t.hi
        if key not in seen:
            seen[key] = arc.on(t)
        return seen[key]
    tp, gp = bracket(evaluate, span, "phi", tol)
    tq, gq = bracket(evaluate, span, "Q", tol)
    demand(inside(tp, core) and inside(tq, core) and tp.hi < tq.lo and gq.hi < gp.lo,
           "overlapping peaks")
    knots = [core.lo+(core.hi-core.lo)*i//PANELS for i in range(PANELS+1)]
    area = I(0)
    for l, r in zip(knots, knots[1:]):
        area += arc.on(I(l, r))["integral"]
    # Positive unresolved slivers at the boundary, bounded by the full supremum.
    pad = I(0, low.hi-low.lo+high.hi-high.lo)*data["density"]
    demand(area.lo > 0, "area")
    return dict(T_phi=tp, T_Q=tq, g_phi=gp, g_Q=gq, separation=gp-gq, area=area+pad,
                ratio_slope=data["ratio"], slivers=pad)


def run(folder):
    files = [folder/k for k in ("fold.json", "report.json")]
    fold, report = map(verified, files)
    demand(fold["passed"] and report["passed"] and len(fold["sections"]) == 5, "inputs")
    demand(report["hashes"][files[0].relative_to(ROOT).as_posix()] == sha(files[0]),
           "mixed inputs")
    amp = box(report["offsets"]["shift_g"])
    integ = box(fold["limits"]["integrated_Q"])
    rows = []
    for z in fold["sections"]:
        e = box(z["epsilon"])
        d = point(z["delta"])
        cut = point(z["cut"])
        demand(e.pair() == (box(fold["limits"]["d"])-d).pair()
               and cut.lo >= (7*e).hi, "section")
        arc = Arc(d, cut)
        result = measure(arc, box(z["Tminus"]), box(z["Tplus"]), e)
        for p in z["points"]:
            q = arc.on(box(p["T"]))
            for k, j in (("phi", "jump"), ("Q", "heat"), ("g", "g")):
                demand(not (box(p[k])-q[j]).sign(), "off-grid cross-check")
        result.update(peak_ratio=result["separation"]/(e*amp),
                      area_ratio=result["area"]/(e*e.sqrt()*integ))
        rows.append(dict(delta=z["delta"], epsilon=z["epsilon"],
                         **{k: v.pair() for k, v in result.items()}))
    return dict(**provenance(("scale_merger", "scale_series", "scale_field", "scale_fold",
               "scale_window", "bridge_thermal", "enclosure", "sextic_box", "rectangle",
               "rectangle_nodes", "upper_bounds", "upper_join", "open_trace", "global_report"),
               files), passed=True, N=N, panels=PANELS, ellipse=50,
               budgets=[[fmt(v.hi) for v in row] for row in error_budgets()], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc = run(args.input.resolve())
    for row in doc["rows"]:
        print(float(row["epsilon"][0]), *[list(map(float, row[k]))
              for k in ("peak_ratio", "area_ratio")])
    write(args.output, doc)
