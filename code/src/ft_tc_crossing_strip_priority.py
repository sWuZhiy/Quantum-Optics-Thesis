"""Near the fold, a uniform orientation theorem for arbitrary relative floors."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_trade import MODULES
from ft_tc_crossing_strip_joint import (Family, Signed, FoldStrip, FoldSlope, peak,
    at_joint, I, S, point, scaled, box, pair, provenance, demand, write, intersect, verified)
from ft_tc_crossing_strip_joint_tip import hull, ONE, contiguous
from ft_tc_crossing_strip_shift import envelope

CODE = (*MODULES,"crossing_strip_priority")
LO = scaled(".400244")
MAX_BUDGET = point(".02")
BINS = 128


def constants(record):
    z = {k:box(v) for k,v in record["coefficients"].items()}
    c = z["contrast"]
    k = z["contrast_Q_minus_P"]/(c*c)
    a,b = z["P_max"]/c,z["Q_center"]/c
    demand(k.lo>2*S and min(a.lo,b.lo)>0,"orientation in the limit")
    return pair(dict(kappa=k,per_budget_P=a,per_budget_Q=b,
                     swapped_P=k-1,swapped_Q=k+1))


def bounds(entry,loss):
    """Enclose a cancellation-free derivative for ALL arc fractions."""
    d = box(entry["delta"])
    records = [r for r in loss["cells"] if box(r["delta"]).lo<d.hi and d.lo<box(r["delta"]).hi]
    t = hull([box(r["gap"]) for r in records])
    h = box(entry["bounds"]["S_joint"])
    n = hull([box(r["penalties"]["lambda_P"]) for r in records])
    price = hull([-box(r["derivatives"]["peak_P"]) for r in records])
    k,k1,s,g = [box(entry["span"][r]) for r in ("K","K1","S1","S2")]
    alpha = (s/h)*(ONE/2-t*k1/(12*k))
    alpha = alpha/(1+t*alpha)
    z = 1+t*alpha
    n = intersect(n,s/(k*h*z*z))
    demand(t.lo>=0 and min(v.lo for v in (k,k1,s,g,n,h,alpha,price))>0,"regular branch")
    # (H/S_J - K(a))/delta, with H=-Q_TT. Coefficients multiply 1,r,-(1-r),r^2.
    A = k*alpha-g/(n*h)
    B = k1+2*k*s/h
    C = k*s/h
    D = t*k*g/(2*h)
    checks = []
    for j in range(BINS):
        v = I(j*S,(j+1)*S)/BINS
        u = 1-v
        L = A/2+B*(1+2*v)/6-C*u/3+D*(1+2*v+3*v*v)/12
        H = A/2+B*(2+v)/6-C*u/6+D*(3+2*v+v*v)/12
        ratio = 1+2*t*(H-v*k1/6)/k
        omega = (2+t*v*k1/(3*k))/(1+ratio.sqrt())
        demand(ratio.lo>0 and 0<omega.lo<=omega.hi<2*S,"weighted integrals")
        diff = (L+(1-omega)*H-v*(ONE/2-omega/6)*k1)/k
        net = price*diff-v*z*20
        demand(net.lo>0 and diff.lo>0,"priority "+str((d.pair(),v.pair(),net.pair())))
        checks.append(dict(fraction=v.pair(),derivatives=pair(
            dict(omega=omega,difference=diff,net=net))))
    contiguous(checks,"fraction",0,S)
    return dict(delta=entry["delta"],gap=t.pair(),K=k.pair(),alpha=alpha.pair(),bins=BINS,
                polynomial=pair(dict(A=A,B=B,C=C,D=D)),derivatives=envelope(checks))


def active(family,d):
    c,w = Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d))
    p,q = [peak(c,w,k) for k in ("P","Q")]
    demand(p["T"].hi<q["T"].lo and min(p["P"].lo,q["Q"].lo)>0,"active")
    return c,w,p,q


def illustration(family):
    """Three independent inversions at the largest allowed squared sum."""
    def crossing(d,mode):
        c,w,p,q = active(family,d)
        if mode=="Q":
            x,z = q,q["P"]/p["P"]-point(".98")
        elif mode=="P":
            x,z = p,p["Q"]/q["Q"]-point(".98")
        else:
            x = at_joint(c,w,I(p["T"].hi,q["T"].lo),q["Q"]/p["P"])
            z = intersect(x["P"]/p["P"],x["Q"]/q["Q"])-point(".995")
        return {k:x[k] for k in ("T","g","P","Q")},z
    result = {}
    for k,left,right in (("Q",".4002440065",".4002440076"),
                         ("joint",".40024454",".40024455"),
                         ("P",".4002447645",".4002447655")):
        d = box([left,right])
        a,b = [crossing(I(v),k)[1] for v in (d.lo,d.hi)]
        answer,z = crossing(d,k)
        demand(a.hi<0<b.lo and not z.sign(),"orientation example "+k)
        result[k]=dict(delta=d.pair(),left=a.pair(),right=b.pair(),values=pair(answer))
    for y in ("P","Q"):
        a,b,c = [box(result[k]["values"][y]) for k in ("P","joint","Q")]
        demand(a.hi<b.lo<b.hi<c.lo,"observed order")
    return result


def run(folder):
    family = Family(folder)
    files = [folder/(k+".json") for k in
             ("summary","fold/limit","fold/joint-tip","fold/loss","trade")]+family.files
    src = provenance(CODE,files)
    doc,limits,tip,loss,examples = map(verified,files[:5])
    demand(all(r["passed"] and r["tip"]==doc["tip"] for r in
               (doc,limits,tip,loss,examples)),"provenance")
    c = box(doc["transport"]["bounds"]["H1"])
    demand(c.hi<0 and c.lo>-20*S,"relative transport")
    contiguous(loss["cells"],"delta",*map(scaled,loss["delta"]))
    end = box(tip["tip"]["d"]).hi
    rows = [bounds(r,loss) for r in tip["cells"] if box(r["delta"]).lo>=LO]
    contiguous(rows,"delta",LO,end)
    _,_,p,q = active(family,I(LO))
    cp = 1-q["P"]/p["P"]
    demand(cp.lo>MAX_BUDGET.hi,"lower seam")
    inversions = illustration(family)
    demand(src["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=I(LO,end).pair(),tip=doc["tip"],
        estimates=constants(limits),max_squared_sum=MAX_BUDGET.pair(),
        lower_contrast=cp.pair(),examples=inversions,derivatives=envelope(rows),cells=rows,
        scope="For 0 < (sqrt(1-rP)+sqrt(1-rQ))^2 <= .02, shifting the fixed sum "
              "of square-root deficits toward a stricter heat requirement always raises "
              "both constrained absolute maxima. The Delta that realizes them decreases.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
