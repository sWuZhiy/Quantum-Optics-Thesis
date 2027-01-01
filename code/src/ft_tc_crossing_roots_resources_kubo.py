"""Frequency-resolved prefactor for the finite-displacement fold."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_fold import (BASE, Fold, load, make_tables, mid, CODES,
        box, provenance, verified, write, pt, demand, I, ONE)
from ft_tc_crossing_roots import alpha
from ft_tc_crossing_roots_response import sinh, cosh, pair_floor, PI
from ft_tc_crossing_scaling_response import modes, third
from ft_tc_crossing_roots_resources import prob_single


def correction(t, delta, g, h, count=16):
    b, j, d = 1/t, pt(".2"), delta/2
    # Monotonicity for ZZ, Z, and XX, with |YY| <= XX in the Z basis.
    r = (sinh(b*d)*sinh(b*d)+(-4*b*j).exp()).sqrt()
    z = sinh(b*d)/r
    zz = 1-2*(-4*b*j).exp()/(r*(r+cosh(b*d)))
    x = sinh(b*h/2)/cosh(b*h/2)
    high = I((2*j*(zz+x*x)+d*z).hi)
    if h.hi == 0:
        low = I((2*j*zz+d*z).lo)
        zfloor = I(zz.lo)
    else:
        u = pair_floor(b,h,delta)
        low, zfloor = I(u["first"].lo), I(u["zz"].lo)
    penalty = third(low,h,delta,zz=zfloor,X=I(x.hi))
    static = 1/(8*g*g)
    lp, hp = ONE, ONE
    for v,w in modes(b,count):
        lower = low*low/(v*low+penalty)
        upper = high*static/(v*static+high)
        a, u = 8*g*g*w*lower, 8*g*g*w*upper
        demand(a.lo > 0 and a.hi <= u.lo and u.hi < ONE.lo, "mode")
        lp /= 1-a
        hp /= 1-u
    tail = (8*g*g*high)/((2*PI*t)*(2*PI*t)*(2*PI*t)*(2*PI*t)*3*count**3)
    demand(tail.hi < ONE.lo and lp.lo < hp.hi, "tail")
    hp /= 1-tail
    return dict(m1=I(low.lo,high.hi).pair(), zz0=zz.pair(), tail=tail.pair(),
                gain=I(lp.lo,hp.hi).pair())


def run():
    paths = [BASE/"fold.json", BASE/"detect"/"fold-limits.json"]
    fold, limits = map(verified,paths)
    demand(fold["passed"] and limits["passed"], "previous certificates")
    row = fold['folds'][1]
    g,t,d,x,b,z,H = [box(row[k]) for k in ("g","T","delta","x","beta","z","eta")]
    model = load(BASE/"nodes.json.gz")
    foo = Fold(make_tables(),model,g)
    xx = foo.evaluate(b,z,x)[3]
    response = alpha(mid(t),d).v+(t-mid(t))*alpha(t,d).d
    a0 = 2*(1/(16*g*g)-response)
    a1 = -4*t*x*x*xx/H
    r0 = 2*(a0/a1).sqrt()
    normal = correction(t,d,g,pt("0"))
    ordered = correction(t,d,g,x.sqrt())
    odds = r0*box(ordered["gain"])/box(normal["gain"])
    rate = box(limits["first"]["rate"])
    demand(a0.lo > 0 and a1.lo > 0 and odds.lo > pt(".71").hi, "monotone side")
    left, right = pt("202.88"), pt("204.37")
    upper = prob_single(left,I(rate.hi),I(odds.lo))
    lower = prob_single(right,I(rate.lo),I(odds.hi))
    demand(upper.hi < pt(".95").lo < lower.lo, "joint crossing")
    code = (*CODES,"crossing_roots_resources_kubo","crossing_roots_resources",
            "crossing_roots_response","crossing_roots_gauge","crossing_scaling_response")
    return dict(**provenance(code,paths), passed=True, rates=rate.pair(),
                fxx=xx.pair(), K0=a0.pair(), K1=a1.pair(), static_odds=r0.pair(),
                quantum_odds=odds.pair(), normal=normal, ordered=ordered,
                optical_NW2=I(left.lo,right.hi).pair(), optical_below_upper=upper.pair(),
                optical_above_lower=lower.pair(),
                scope="Limiting three-temperature gate, not a finite-W bound.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    demand(not args.output.exists(), "output exists")
    write(args.output, run())
