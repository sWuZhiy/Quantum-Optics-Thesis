"""Resolve the two stronger cuts and retain a nonzero far-field margin."""
import argparse
from math import comb, factorial
from pathlib import Path

from ft_tc_deep_slice import cover, audit, pair, T, LOG, BETA, HC, RADIUS
from ft_tc_deep_slice_more import SOURCES, LABEL, ORDER, DEG
from ft_tc_enclosure import I, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_scale_series import root, mid, intersect
from ft_tc_upper_join import verified

SETTINGS = (("0.3995",".00325","7e-9"),("0.3985",".00585","8e-9"))
CODE = (*SOURCES,"deep_slice","deep_slice_refined","global","rectangle","scale_series","upper_join")


class Fixed:
    def __init__(self,row):
        self.a = [box(y) for y in row["a"]]
        self.at = [box(y) for y in row["a_T"]]
        self.n = len(self.a)
        demand(self.n==len(self.at) and self.n in (7,8),"field order")

    def value(self,x,j=0,thermal=False):
        r,u = HC*HC,I(x.hi)
        demand(0<=x.lo<=x.hi<r.lo and 0<=j<=2,"Taylor domain")
        n = self.n
        rem = sum((comb(j,i)*(factorial(n)//factorial(n-i))*factorial(j-i)
                   *power(u,n-i)/power(r-u,1+j-i) for i in range(j+1)),ZERO)/power(r,n)
        y = ZERO
        c = self.at if thermal else self.a
        for k in range(n-1,j-1,-1):
            y = x*y-c[k]*(factorial(k)//factorial(k-j))
        return y+pm(LOG*(1+BETA/RADIUS if thermal else T)*rem)


def saddle(v,x,m):
    """Inner stationary barrier. First use curvature to discard both edges."""
    convex = -v(I(0,x.hi),2)
    b,B = I(convex.lo),I(convex.hi)
    bracket = I((b*x/(b+2*B)).lo,(B*x/(B+2*b)).hi)
    d = lambda y:m-v(y)-y*v(y,1)
    dd = lambda y:-2*v(y,1)-y*v(y,2)
    demand(b.lo>0 and 0<bracket.lo<=bracket.hi<x.lo and dd(bracket).hi<0,"barrier shape")
    y = root(bracket,d,dd)
    h = mid(y)
    trial = h*(m-v(h))
    maximum = trial+d(y)*(y-h)
    height = intersect(I(trial.lo,maximum.hi),2*convex*power(x,3)/27)
    demand(height.lo>0 and not d(y).sign(),"intervening barrier")
    return y,height


def analyze(row,old,cut,kappa):
    f = Fixed(row)
    v = f.value
    domain = I(0,cut.hi)
    c,edge = v(domain,2),v(cut,1)
    demand(c.hi<0 and edge.hi<0 and v(ZERO,1).lo>0,"strict maximum")
    x = root(domain,lambda u:v(u,1),lambda u:v(u,2))
    x = intersect(x,box(old["x"]))
    trial = mid(x)
    q = v(trial)
    m = intersect(box(old["M"]),I(q.lo,(q+v(x,1)*(x-trial)).hi))
    A = I(m.lo)-kappa
    alpha = -f.a[0]
    demand((A-alpha).lo>0 and (m-A).lo>=kappa.hi>0 and x.lo>0 and x.hi<cut.lo
           and not v(x,1).sign(),"separated field")
    y,height = saddle(v,x,m)
    p = x*m
    rt = v(x,thermal=True)
    values = dict(cut=cut,kappa=kappa,A=A,M=m,alpha=alpha,Rxx=c,Rx_end=edge,
                  g=1/(4*m.sqrt()),x=x,P=p,phi=p.sqrt(),Q=T*x*rt,Rt=rt,saddle=y,
                  barrier=height,N_thermal=T/height)
    for k in ("g","x","P","phi","Q","barrier","N_thermal"):
        values[k] = intersect(values[k],box(old[k]))
    return values


def run(folder):
    files = [folder/k for k in ("slice.json","slice_nodes.json","slice_more.json")]
    src = provenance(CODE,files)
    prior,nodes,fine = map(verified,files)
    demand(prior["passed"] and fine["order"]==ORDER and fine["degree"]==DEG and
           fine["delta"]==LABEL and prior["T"]==fine["T"]==nodes["T"]==fmt(T.lo),"inputs")
    base = prior["cases"][0]["values"]
    cases = []
    for label,limit,gap in SETTINGS:
        ref, = [r for r in prior["cases"] if r["delta"]==label]
        old = ref["values"]
        row, = [r for r in nodes["rows"] if r["delta"]==label]
        if label==LABEL:
            demand(row["contour"]==fine["contour"],"new disk")
            for k in ("a","a_T"):
                demand(all(not (box(a)-box(b)).sign()
                           for a,b in zip(row[k],fine[k][:7],strict=True)),"moment match")
            row = fine
        cut = point(limit)
        z = analyze(row,old,cut,point(gap))
        tiles = cover(point(label),z["A"],cut)
        audit(tiles,cut)
        ratios = {k:z[k]/box(base[k]) for k in ("P","phi","Q","barrier","N_thermal")}
        print(label,pair(ratios),flush=True)
        cases.append(dict(delta=label,order=len(row["a"]),values=pair(z),
                          ratio_to_40005=pair(ratios),cells=tiles))
    demand(src["hashes"]==provenance(CODE,files)["hashes"],"drift")
    return dict(**src,passed=True,T=fmt(T.lo),cases=cases,
                scope="Fixed T. For x>=cut, R(x)<A<=M-kappa. No temperature drift.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.input.resolve()))
