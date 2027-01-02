"""Compare the two full-temperature maxima to the zero-temperature jump."""
import argparse
from pathlib import Path
from ft_tc_excess_join import BASE
from ft_tc_excess_lower import (Anchored, CODE, SPAN, Lower, check_station,
    I, fmt, box, scaled, point, pair, verified, provenance, demand, write, contiguous)
from ft_tc_excess_near import Surface, BAND
from ft_tc_scale_series import intersect

NAMES = (*CODE, "excess_lower", "excess_join", "excess_across")
REGION = I(SPAN.lo, BAND.hi)
LEFT, RIGHT = point(".136"), point(".142")
TOP = point(".166")


def baseline(zero, d):
    slopes = [box(v["dP0"]) for v in zero["strips"] if box(v["delta"]).hi > REGION.lo]
    slope = I(min(s.lo for s in slopes), max(s.hi for s in slopes))
    demand(slope.hi < 0, "baseline")
    candidates = []
    for row in zero["rows"]:
        anchor = box(row["delta"])
        if anchor.lo >= REGION.lo:
            candidates.append(box(row["P0"])+slope*(d-anchor))
    best = candidates[0]
    for x in candidates[1:]:
        best = intersect(best, x)
    return best


def bound(c, t):
    v = check_station(c, t)
    x = v["x"]
    demand(v["F"].hi < 0 and x.lo > 0, "continuous or unresolved")
    s = c.at(t)
    xt = -s.val(x, 1, 1)/s.val(x, 2)
    pt = s.val(x)*xt + x*s.val(x, 0, 1)
    return v["P"], pt


def inspect(c, p0):
    def visit(t, depth=0):
        try:
            if t.lo >= RIGHT.hi:
                # After the bracket, a direct height bound also works on
                # tiles that contain the end of first-order coexistence.
                v = check_station(c, t)
                if v["P"].hi < p0.lo:
                    return [dict(T=t.pair(), below=fmt(v["P"].hi-p0.lo))]
            p, pt = bound(c, t)
            demand(pt.hi < 0, "optical drop")
            return [dict(T=t.pair(), Pt=pt.pair())]
        except ArithmeticError:
            if depth == 10:
                raise
            m = (t.lo+t.hi)//2
            return visit(I(t.lo,m),depth+1)+visit(I(m,t.hi),depth+1)
    end = TOP.hi if c.d.hi <= SPAN.hi else scaled(".15")
    part = visit(I(LEFT.lo, RIGHT.hi))+visit(I(RIGHT.hi,end))
    contiguous(part, "T", LEFT.lo, end)
    a, b = [bound(c,t)[0]-p0 for t in (LEFT, RIGHT)]
    demand(a.lo > 0 > b.hi, "endpoint signs "+str((c.d.pair(),a.pair(),b.pair())))
    r = I(min(box(v["Pt"]).lo for v in part if box(v["T"]).hi <= RIGHT.hi),
          max(box(v["Pt"]).hi for v in part if box(v["T"]).hi <= RIGHT.hi))
    zero = intersect(LEFT-a/r, RIGHT-b/r)
    demand(LEFT.hi < zero.lo <= zero.hi < RIGHT.lo, "crossing")
    return dict(**pair(dict(delta=c.d, P0=p0, at136=a, at142=b, Tzero=zero)), cells=part)


def run():
    f = Anchored()
    files = [BASE/k for k in ("zero/zero.json", "near/join.json", "near/mid.json",
                              "near/lower.json", "near/warm.json")]
    z, j, m, l, w = map(verified, files)
    demand(all(a["passed"] for a in (z,j,m,l,w)), "prior certificate")
    contiguous(z["strips"], "delta", scaled(".39"), REGION.hi)
    demand(j["delta"] == REGION.pair() and j["T_P_below"] == fmt(LEFT.lo)
           and j["T_Q_above"] == fmt(RIGHT.hi) and box(m["windows"]["Q"]).hi < scaled(".15")
           and box(l["T"]).hi == TOP.lo == box(w["T"]).lo, "peak windows")
    info = provenance(NAMES, [*files,*f.files])
    rows = []
    for i in range(120):
        d = I(*(REGION.lo+(REGION.hi-REGION.lo)*k//120 for k in (i,i+1)))
        c = Lower(f,d) if d.hi <= SPAN.hi else Surface(f,d)
        rows.append(inspect(c, baseline(z, d)))
        if i%10 == 0:
            print(i,len(rows[-1]["cells"]),flush=True)
    contiguous(rows,"delta",REGION.lo,REGION.hi)
    demand(info == provenance(NAMES, [*files,*f.files]), "input drift")
    return dict(**info, passed=True, delta=REGION.pair(), rows=rows,
                scope="A unique optical return in (.136,.142), not a count at all T.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    write(parser.parse_args().output, run())
