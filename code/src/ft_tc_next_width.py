"""Enclose the s^2 correction to the relative widths of two FT-TC folds.

Interval Newton refinement uses existing isolated roots. Independent periodic
traces supply weighted order six via the positive simplex representation.
"""
import argparse
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, ONE, ZERO, quartic_box, scaled
from ft_tc_fold_correction import quartic, inverse_coefficients, box
from ft_tc_global_report import ROOT, OLD, demand, sha, write
from ft_tc_projection_audit import closed_walks

GLOBAL = OLD.parent/"2027-01-01-ft-tc-global"
ORDER = 6


def intersect(a, b):
    return I(max(a.lo,b.lo),min(a.hi,b.hi))


def middle(a):
    return I((a.lo+a.hi)//2)


def narrow_fold(original, peak):
    """Interval Newton inclusion using the mean Jacobian in (u,s) coordinates."""
    t, d = box(original["T"]), box(original["delta"])
    history = []
    for _ in range(5):
        f = quartic(t,d,peak)
        demand(not f[0,0].sign() and not f[1,0].sign(), "fold left box")
        if max(t.hi-t.lo, d.hi-d.lo) < 10**20:
            return t,d,f,history
        v = quartic(middle(t),middle(d),peak)
        a,b,c,e = f[1,0],f[0,1],2*f[2,0],f[1,1]
        det = a*e-b*c
        demand(det.sign(),"Jacobian not invertible")
        du = (b*v[1,0]-e*v[0,0])/det
        ds = (c*v[0,0]-a*v[1,0])/det
        dt,dd = (-ds,du) if peak else (du,-ds)
        t,d = intersect(t,middle(t)+dt),intersect(d,middle(d)+dd)
        history.append(dict(T=t.pair(),delta=d.pair(),det=det.pair()))
    raise ArithmeticError("fold refinement stalled")


def narrow_root(original, fixed, peak):
    """Refine a single simple root along Delta (peak) or T (touch)."""
    y = box(original)
    def evaluate(x):
        return quartic_box(fixed,x,"delta") if peak else quartic_box(x,fixed,"beta")
    for _ in range(5):
        f = evaluate(y)
        demand(not f.v.sign() and f.d.sign(), "invalid or nonsimple root")
        if y.hi-y.lo < 10**21:
            return y
        slope = f.d if peak else -f.d/(y*y)
        y = intersect(y,middle(y)-evaluate(middle(y)).v/slope)
    raise ArithmeticError("root refinement stalled")


class Series:
    """Ordinary powers of r through order six. All operations truncate formally."""
    def __init__(self, value):
        if isinstance(value, int):
            value = I(value*S)
        if isinstance(value, I):
            value = [value]
        demand(len(value)<=ORDER+1, "series too long")
        self.c = value+[ZERO]*(ORDER+1-len(value))

    def __getitem__(self, i):
        return self.c[i]

    def __neg__(self):
        return Series([-v for v in self.c])

    def __add__(self, other):
        if not isinstance(other, Series):
            other = Series(other)
        return Series([u+v for u,v in zip(self.c,other.c,strict=True)])

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series([u*other for u in self.c])
        return Series([sum((self[j]*other[k-j] for j in range(k+1)),ZERO) for k in range(ORDER+1)])

    __rmul__ = __mul__

    def inv(self):
        out = [self[0].inv()]
        for k in range(1,ORDER+1):
            out.append(-sum(self[j]*out[k-j] for j in range(1,k+1))*out[0])
        return Series(out)

    def exp(self):
        out = [self[0].exp()]
        for k in range(1,ORDER+1):
            out.append(sum(self[j]*j*out[k-j] for j in range(1,k+1))/k)
        return Series(out)

    def sqrt(self):
        out = [self[0].sqrt()]
        for k in range(1,ORDER+1):
            out.append((self[k]-sum(out[j]*out[k-j] for j in range(1,k)))/(2*out[0]))
        return Series(out)


def walk_evaluator(bond, field):
    """Normalized simplex over m cyclic time segments, with repeated-node derivatives."""
    @lru_cache(None)
    def center(nodes):
        if nodes[0] == nodes[-1]:
            y = (-I(nodes[0])).exp()
            for j in range(2,len(nodes)):
                y = y/j
        else:
            y = (center(nodes[:-1])-center(nodes[1:]))/I(nodes[-1]-nodes[0])
        demand(y.lo>0,"loss of simplex precision")
        return y

    @lru_cache(None)
    def energy(site):
        return site[0]*bond+site[1]*field

    @lru_cache(None)
    def increments(labels):
        if not labels:
            return Series(1)
        return increments(labels[:-1])*Series([ZERO]+[-z for z in energy(labels[-1]).c[1:]])

    @lru_cache(None)
    def origin(site):
        return middle(energy(site)[0]).lo

    def evaluate(labels):
        xs = tuple(origin(site) for site in labels)
        radius = max((energy(site)[0]-I(origin(site))).mag() for site in labels)
        factor = I(-radius,radius).exp()
        result = Series(center(tuple(sorted(xs)))*factor)
        # Duplicates remain distinct positions in combinations_with_replacement.
        for order in range(1,ORDER+1):
            for extra in combinations_with_replacement(labels,order):
                nodes = tuple(sorted(xs+tuple(origin(site) for site in extra)))
                result += increments(extra)*(center(nodes)*factor)
        return result
    return evaluate


def periodic_quartic(t, d, peak, coeffs):
    """Compose a4 with u(r)=sum_j coeffs[j] r^j, s=r^2."""
    u = Series(coeffs)
    s = Series([ZERO,ZERO,ONE])
    temp,delta = (t-s,d+u) if peak else (t+u,d-s)
    b = temp.inv()
    bond = b*I(-S//5)
    field = (b*delta)*I(S//2)
    left,right = (-bond+field).exp(),(-bond-field).exp()
    gap = ((left-right)*(left-right)+4*(2*bond).exp()).sqrt()
    inverse = 2*(left+right+gap).inv()
    rho = (left+right-gap)*inverse*I(S//2)
    walk = walk_evaluator(bond,field)
    def cyclic(n,k):
        raw = sum(count*walk(labels) for labels,count in closed_walks(n,2*k))
        for _ in range(2*k):
            raw = raw*b
        for _ in range(n):
            raw = raw*inverse
        return raw*(ONE/(n*2*k*4**k))
    gapinv = (1-rho).inv()
    p3,p4 = cyclic(3,1),cyclic(4,1)
    p = (p4-rho*p3)*gapinv
    minority = (p3-p4)*(rho*rho).inv()*gapinv
    q3 = cyclic(3,2) - (p*p+rho*minority*minority)
    q4 = cyclic(4,2) - (p*p+rho*rho*minority*minority)*I(3*S//2)
    q = (q4-rho*q3)*gapinv
    return -temp*(q-p*p*I(S//2))


def extend(t,d,peak,f):
    c,m,k = inverse_coefficients(f)
    first = c/2
    coeffs = [ZERO,first,m,k*first]
    scale = 2*first*f[2,0]
    checks = []
    for order in (5,6,7):
        fpath = periodic_quartic(t,d,peak,coeffs)
        demand(all(not v.sign() for v in fpath.c[:order]),"lower order mismatch")
        checks.append([v.pair() for v in fpath.c])
        if order <= ORDER:
            coeffs.append(-fpath[order]/scale)
    return c,m,k,coeffs[4],coeffs[5]/first,checks


def compare(fold_t, fold_d, c, k, h, record, peak):
    key = "T" if peak else "delta"
    fixed = I(scaled(record[key]))
    distance = (fold_t if peak else fold_d)-fixed
    demand(distance.lo>0, "wrong side of fold")
    a,b = (narrow_root(record[j],fixed,peak) for j in ("left","right"))
    width = b-a
    previous = box(record["width"])
    demand(previous.lo<=width.lo<=width.hi<=previous.hi and width.lo>0, "width drift")
    pred0 = c*distance.sqrt()
    pred1 = pred0*(1+k*distance)
    pred2 = pred0*(1+k*distance+h*distance*distance)
    demand(min(p.lo for p in (pred0,pred1,pred2))>0, "negative width prediction")
    e0,e1,e2 = (width/p-1 for p in (pred0,pred1,pred2))
    demand(0<e2.lo<=e2.hi<e1.lo and e0.sign() and e1.hi<min(abs(e0.lo),abs(e0.hi)),
           "uncertain improvement")
    return {key:record[key],"s":distance.pair(),"left":a.pair(),"right":b.pair(),
            "width":width.pair(),"third":pred2.pair(),"relative_first":e0.pair(),
            "relative_second":e1.pair(),"relative_third":e2.pair()}


def evaluate():
    base = Path(__file__).resolve()
    paths = [base]+[base.with_name("ft_tc_"+s+".py") for s in
                    ("enclosure","fold_correction","projection_audit","global_report","open_trace")]
    cert = OLD/"certificate.json"
    summary,prior,independent = GLOBAL/"summary.json",GLOBAL/"correction.json",GLOBAL.parent/"2027-01-01-ft-tc-upper/projection.json"
    paths.extend((cert,summary,prior,independent))
    def hashes():
        return {p.relative_to(ROOT).as_posix():sha(p) for p in paths}
    before = hashes()
    cert,summary,prior,independent = [json.loads(p.read_bytes()) for p in (cert,summary,prior,independent)]
    for doc in (summary,prior,independent):
        demand(doc["J"]=="-0.2" and doc["omega"]=="1", "model changed")
        for file,checksum in doc["hashes"].items():
            if file in before:
                demand(checksum==before[file], "inconsistent archived inputs")
    out = dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
               hashes=before,seed=None,J="-0.2",omega="1",order=ORDER,scale=str(S))
    for label in ("peak","touch"):
        fold = summary["folds"][label]
        demand(all(fold[k]==cert["folds"][label][k] for k in ("T","delta")), "fold mismatch")
        peak = label=="peak"
        t,d,f,history = narrow_fold(fold,peak)
        c,m,k,n,h,checks = extend(t,d,peak,f)
        for name,val in (("C",c),("midpoint_drift",m),("K",k)):
            bound = box(prior[label][name])
            demand(bound.lo<=val.lo<=val.hi<=bound.hi,"older coefficient mismatch")
        key = "T" if peak else "delta"
        verified = []
        for row in summary["widths"]:
            if key not in row:
                continue
            ref, = (r for r in cert["lines" if peak else "pocket"] if r[key]==row[key])
            demand([edge["bracket"] for edge in ref["roots"]]==[row["left"],row["right"]],
                   "root mismatch")
            verified.append(compare(t,d,c,k,h,row,peak))
        demand(len(verified)==(7 if peak else 4), "missing sections")
        # Numerical second difference only. No certification of a finite-s remainder.
        def rounded(x):
            from fractions import Fraction
            value = Fraction(x)*S
            return I(value.numerator//value.denominator,-(-value.numerator//value.denominator))
        q,r = independent["results"][-1]["folds"][label]["estimates"][-2:]
        diagnostic = (rounded(q["K"])-rounded(r["K"]))/(rounded(q["s"])-rounded(r["s"]))
        demand((diagnostic/h-1).mag()<scaled("1e-8"),"difference check")
        out[label] = dict(T=t.pair(),delta=d.pair(),contractions=history,C=c.pair(),K=k.pair(),
                          H=h.pair(),midpoint_drift=m.pair(),midpoint_second=n.pair(),
                          checks=checks,comparisons=verified,
                          diagnostic_H_from_projection=diagnostic.pair())
    demand(before==hashes(), "input changed")
    return out


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    target = cli.parse_args().output
    if target.exists():
        raise FileExistsError(target)
    result = evaluate()
    write(target,result)
    for name in ("peak","touch"):
        print(name,result[name]["H"],len(result[name]["comparisons"]))
