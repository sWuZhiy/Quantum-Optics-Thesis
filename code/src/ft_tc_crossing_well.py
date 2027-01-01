"""Nonzero local wells on the normal path g=g_star, and a finite-N test.

Even/odd determinants certify free-energy levels on whole intervals. The
finite-oscillator bound uses Jensen and the windowed path estimate, and
does not identify a static Boltzmann ratio with a quantum probability.
"""
import argparse
from pathlib import Path
from ft_tc_crossing_fredholm import (Fredholm, inputs, SOURCES, pt, S, I, ZERO, upper,
    lower, mid, power, fmt, exp, demand)
from ft_tc_crossing_levels import positive, global_normal, extremum, separation
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

CODE = (*SOURCES,"crossing_levels","crossing_well","upper_join")
HALF_FIELD = pt(".54")
LOG2LO = pt(".69314718")
LOG2HI = pt(".69314719")


def box(p):
    return I(pt(p[0]).lo,pt(p[1]).hi)


def asymptotics(fold):
    c = {k:box(v) for k,v in fold["constants"].items()}
    a,b,f = c["B_cont"]/2,c["a6"],c["F_T"]
    r = f*f/(4*a*b)
    demand((r-pt(".75")).lo>0 and (1-r).lo>0, "two stationary points")
    h = (f*f-3*a*b).sqrt()
    y0,y1 = (f-h)/(3*b),(f+h)/(3*b)
    v = lambda y:y*(a-f*y+b*y*y)
    barrier = v(y0)-v(y1)
    depth = v(y1)
    curvature = 2*a-2*f*f/(3*b)
    demand(curvature.hi<0 and depth.lo>0 and barrier.lo>0, "metastable regime")
    demand(not (barrier-b*power(y1-y0,3)/2).sign(), "cubic gap")
    ratio = depth/barrier
    k = b*(y1-y0)*power(y0.sqrt()+y1.sqrt(),2)/2
    return dict(index=r,Bspin=curvature,saddle=y0,well=y1,peak_cost=depth,
                saddle_cost=v(y0),barrier=barrier,ratio=ratio,k=k,
                peak_fraction_at_double=exp(-ratio*I(LOG2LO.lo,LOG2HI.hi)))


def bound_tail(z,m,s,barrier):
    """Upper bound for outer quadrature mass at any N with N*barrier/T>=ln 2."""
    t = 1/z.b
    demand(pt(".19").hi<t.lo<t.hi<pt(".23").lo and m.lo>0, "thermal range")
    demand(exp(LOG2LO).hi<2*S<exp(LOG2HI).lo,"log bracket")
    scale = power(s,3)
    q = lower(LOG2LO*t/barrier)
    nfloor = q.lo//S
    demand(nfloor>=10**6, "spin contraction")
    # Static ring correction <= 2 by the minorization estimate.
    demand(exp(pt(".4")*z.b).hi<10*S and (10*power(pt(".9"),100)).hi<S, "spin tail")
    side = pt("2.1")*s
    readout = pt("2.68")*s
    r = lower(m.sqrt()*(readout.sqrt()-side.sqrt()))
    start = lower(pt(".0025")*s)
    v = lower(6*scale)
    u = upper(pt(".02")*scale)
    small = positive([-a for a in z.level(m,start,u)],ZERO,start)
    large = positive(z.level(m,HALF_FIELD,v),lower(side),HALF_FIELD)
    sep = separation(z,m,lower(side),upper(side),v)
    demand((16*m*m*HALF_FIELD).lo>S and r.lo>0,"far field")
    # Beyond sqrt(X), D >= v + m (h-sqrt(X))^2.
    span = HALF_FIELD.sqrt()+(1/(nfloor*z.b*m)).sqrt()
    ratio = 2*span/start.sqrt()*exp(-nfloor*z.b*(v-u))
    blur_exp = lower(4*nfloor*t*r*r)
    # Avoid evaluating exponentials at huge arguments. Cap below at 128.
    leak = 2*exp(-I(min(blur_exp.lo,128*S)))
    bound = upper(exp(z.b/2)*(ratio+leak))
    demand(bound.hi<pt("1e-25").lo,"tail")
    return dict(minimum_N=nfloor,inner=small,outer=large,second_gap=fmt(sep.lo),
                static_ratio_upper=fmt(ratio.hi),blur_exponent=fmt(blur_exp.lo),
                readout_x=readout.pair(),probability_upper=fmt(bound.hi))


def solve(folder,fold,label):
    t0,d = box(fold["T"]),box(fold["delta"])
    m = box(fold["constants"]["alpha"])
    s = pt(label)
    t = t0-s
    z = Fredholm(folder,fmt(mid(d).lo),fmt(mid(t).lo),jets=0,domain=(t,d))
    proof = global_normal(z,m,HALF_FIELD)
    scale = power(s,3)
    tol = upper(pt(".000001")*scale)
    left = extremum(z,m,(lower(pt("2.70")*s),upper(pt("3.34")*s)),True,tol)
    right = extremum(z,m,(lower(pt("3.34")*s),upper(pt("4.5")*s)),False,tol)
    barrier = box(left["D"])-box(right["D"])
    demand(barrier.lo>0 and box(right["D"]).lo>0,"two distinct levels")
    tail = bound_tail(z,m,s,barrier)
    out = dict(s=label,T=t.pair(),normal=proof,saddle=left,well=right,
               barrier=barrier.pair(),normalized=(barrier/scale).pair(),
               ratio=(box(right["D"])/barrier).pair(),tail=tail)
    print(label, [float(u) for u in out["ratio"]],tail["minimum_N"],
          float(tail["probability_upper"]),flush=True)
    return out


def run(folder,fold_file):
    paths = [*inputs(folder,"weak",8),fold_file]
    meta = provenance(CODE,paths)
    fold = verified(fold_file)
    a = asymptotics(fold)
    cases = [solve(folder,fold,u) for u in (".01",".005",".003",".001",".0003",".0001",".00001")]
    demand(meta["hashes"]==provenance(CODE,paths)["hashes"],"source drift")
    return dict(**meta,passed=True,constants={k:v.pair() for k,v in a.items()},cases=cases,
                scope="At least one local maximum and minimum in the indicated intervals. "
                "The static contrast condition is used only to specify physical sizes.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--fold",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.fold.resolve()))
