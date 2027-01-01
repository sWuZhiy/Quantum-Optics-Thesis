"""Uniform shifted far-field exclusion on T=0.125 +/- 1e-6."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ft_tc_deep_slice import DEGREE, END, audit
from ft_tc_deep_slice_band import BAND
from ft_tc_enclosure import I, S, fmt, scaled
from ft_tc_global import P, exponential, ingredients
from ft_tc_global_report import write
from ft_tc_open_trace import demand, XMAX
from ft_tc_rectangle import transform
from ft_tc_rectangle_nodes import roots
from ft_tc_scale_field import box, point, power, provenance
from ft_tc_upper_bounds import enclose, show, square, tail
from ft_tc_upper_join import verified

N = 8
RHO = F(10000)
MAJOR = 10**16
ERROR = scaled("1e-14")
SCHUR = scaled(".3")
MID = (I(BAND.lo).inv()+I(BAND.hi).inv())/2
HALF = (I(BAND.lo).inv()-I(BAND.hi).inv())/2
SHAPE = {"W":41,"shift":41,"trace":41,"det":40,"ring":41}
MODULES = ("deep_slice_far","deep_slice","deep_slice_band","deep_slice_nodes",
           "global","global_report","rectangle","rectangle_nodes","scale_field",
           "upper_bounds","enclosure","upper_join","sextic_box","open_trace")


def bounds(d,A):
    r = enclose((RHO+1/RHO)/2)*HALF
    lo,hi = MID-r,MID+r
    v,w = (-lo*d).exp(),(-lo*(point(".4")+d/2)).exp()
    lam = point(".98")
    margin = (1-lam)*(lam-v)-w*w
    demand(lo.lo>0 and margin.lo>0 and 0<A.lo==A.hi and
           (16*A*A*I(END)).lo>S and END<=XMAX*S,"ellipse or tail")
    a = (1+2*w*w+v*v).sqrt()/lam
    R = point(".36")
    arg = hi*R.sqrt()/2
    u = (arg.exp()+(-arg).exp())/2-1
    b2,D = 4*u/(lam*lam),2*u/lam
    L = (hi*A*R).exp()
    W = 4*L+4*R+D*D/R
    C = square(L+R)*(L+a)+(L+2*R)*b2+D*b2
    G = W*C+4*b2*square(D+R)
    magnitudes = dict(W=W,shift=L+R,trace=2*G,det=G*G/(R-I(SCHUR)),
                      ring=(3*hi*A*I(END)).exp()+8*(3*hi*I(END).sqrt()/2).exp()/power(lam,3))
    err = enclose(tail(N,RHO,MAJOR))
    demand(R.lo>SCHUR and max(z.hi for z in magnitudes.values())<MAJOR*S
           and err.hi<ERROR,"alias budget")
    return show(dict(**magnitudes,margin_min=margin,lo_min=lo,hi=hi,error=err))


def node(args):
    d,A,i = args
    b = MID+HALF*roots(N)[i]
    z = ingredients(b.inv(),d,DEGREE)
    L,x = exponential(b*A,DEGREE),z["x"]
    W = 4*L-4*x-z["xv"]
    y = L-x
    def entry(i,j):
        a,p,q,r = [m[i][j] for m in z["m"]]
        C = y*y*((L if i==j else 0)-a)-(L-2*x)*p-q
        return W*C-4*(r-2*x*q+x*x*p)
    l,m,n = entry(0,0),entry(0,1),entry(1,1)
    det = (l*n-m*m).exact_zeros(1)
    lead = 16*z["gap"]*b*(A-z["a"])
    demand(lead.lo>0 and not (det.t[1]-lead).sign(),"determinant check")
    L0 = z["L"]
    ring = z["ring"]-L0*L0*L0+L*L*L
    out = [W.t,y.t,(l+n).t,det.t[1:],ring.t]
    demand(tuple(map(len,out))==tuple(SHAPE.values()),"layout")
    return [v for group in out for v in group]


def cover(rows,cut):
    coeff = []
    for base,*higher in zip(*transform(rows)):
        r = sum(v.mag() for v in higher)
        coeff.append(base+I(-r,r))
    polys,start = {},0
    for k,n in SHAPE.items():
        polys[k] = P(coeff[start:start+n])
        start += n
    def visit(l,r,k):
        x = I(l,r)
        y = polys["ring"].interval(x).lo-ERROR
        if y>0:
            return [dict(x=x.pair(),ring=fmt(y))]
        if r<=SCHUR:
            z = {name:f.interval(x).lo-ERROR for name,f in polys.items() if name!="ring"}
            if min(z.values())>0:
                return [dict(x=x.pair(),schur={key:fmt(v) for key,v in z.items()})]
        demand(k<26,"far temperature unresolved "+str(x.pair()))
        m = (l+r)//2
        return visit(l,m,k+1)+visit(m,r,k+1)
    return visit(cut.lo,SCHUR,0)+visit(SCHUR,END,0)


def run(folder,workers):
    path = folder/"slice_refined.json"
    src = provenance(MODULES,[path])
    data = verified(path)
    demand(data["passed"] and data["T"]=="0.125","reference")
    cases = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row in data["cases"]:
            d = point(row["delta"])
            A,k,M,cut = [box(row["values"][key]) for key in ("A","kappa","M","cut")]
            demand(k.lo>0 and k.hi<=(M-A).lo,"comparison")
            proof = bounds(d,A)
            rows = list(pool.map(node,[(d,A,i) for i in range(N)]))
            digest = sha256(json.dumps([[z.pair() for z in row] for row in rows],
                                       separators=(",",":")).encode()).hexdigest()
            cells = cover(rows,cut)
            audit(cells,cut)
            cases.append(dict(delta=row["delta"],far=k.pair(),A=A.pair(),M=M.pair(),
                              cut=fmt(cut.lo),cells=cells,bounds=proof,nodes_sha256=digest))
            print(row["delta"],len(cells),flush=True)
    demand(src["hashes"]==provenance(MODULES,[path])["hashes"],"source drift")
    return dict(**src,passed=True,T=BAND.pair(),workers=workers,cases=cases,N=N,
                degree=DEGREE,ellipse=str(RHO),majorant=MAJOR,budget=fmt(ERROR),
                scope="For x >= cut, R(T,x) < A <= M(T0) - far, T0=.125.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--workers",type=int,default=2)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.input.resolve(),opt.workers))
