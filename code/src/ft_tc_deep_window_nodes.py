"""Fixed Delta=0.40005 cold and hot interpolation nodes for the global field test."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
import json
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, ZERO
from ft_tc_global import P, exponential, sym, times, schur
from ft_tc_low_window import hot, hot_node
from ft_tc_open_trace import XMAX, demand, short_trace, exp_moments, frac
from ft_tc_scale_field import point, provenance
from ft_tc_sextic_box import sextic_box

DELTA = "0.40005"
D = point(DELTA)
N, DEGREE = 64,40
EDGES = (".09",".14",".36",".601")
CENTER = (point(EDGES[0]).inv()+point(EDGES[1]).inv())/2
WIDTH = (point(EDGES[0]).inv()-point(EDGES[1]).inv())/2
LABELS = ("W","shift","trace","det","ring","alpha","a4")
SIZES = (DEGREE+1,DEGREE+1,DEGREE+1,DEGREE-2,DEGREE+1,1,1)
MODULES = (*hot.MODULES,"deep_window_nodes","low_window","bridge_thermal","scale_window",
           "scale_series","scale_field","upper_join")


def down_trace(t):
    """n=3, down/down ends. Shift E by +1/10 to keep the same 220-term bound."""
    d = F(DELTA)
    beta = t.inv()
    b = F(beta.lo*10**24//S,10**24)
    shift = F(1,10)
    energies = []
    for state in range(8):
        s = [-1]+[2*((state>>k)&1)-1 for k in range(3)]+[-1]
        bonds = sum(a*c for a,c in zip(s,s[1:]))
        energies.append(-F(bonds,5)+d*(sum(s[1:-1])-1)/2)
    vals = exp_moments([-b*(e+shift) for e in energies],b/2,3,DEGREE)
    # Undo the scalar shift at the rational center. Coefficients are positive
    # Dyson integrals, so the real-parameter perturbation is multiplicative.
    perturbation = I((beta-frac(b)).mag())*frac(max(map(abs,energies)))
    factor = (frac(b*shift)+I(-perturbation.hi,perturbation.hi)).exp()
    ratio = beta*frac(1/b)
    out = []
    for y in vals:
        demand(y.hi>=0,"trace sign")
        out.append(I(max(0,y.lo),y.hi)*factor)
        factor = factor*ratio*ratio
    y = beta*3/2
    bound = 8*(beta*frac(max(map(abs,energies)))).exp()
    for j in range(1,2*DEGREE+1):
        bound = bound*y/j
    ratio = y*y*XMAX/((2*DEGREE+1)*(2*DEGREE+2))
    demand(ratio.hi<S,"trace tail")
    return P([*out,I(0,(bound/(1-ratio)).hi)])


def ingredients(t):
    """Assemble open-segment moments, using the shifted three-site trace."""
    beta = t.inv()
    j = point("-.2")
    a,b,c = ((-beta*(j-D/2)).exp(),(beta*j).exp(),(-beta*(j+D/2)).exp())
    disc = ((a-c)*(a-c)+4*b*b).sqrt()
    inv = 2/(a+c+disc)
    local = sextic_box(t,D)
    alpha = -local["a2"]
    L = exponential(alpha*beta,DEGREE)
    x = P([ZERO,ONE]+[ZERO]*(DEGREE-1))
    A = sym(*(x*0+z*inv for z in (a,b,c)))
    def trace(n,ends=None,extra=0):
        return P(short_trace(t,D,n,ends,DEGREE+extra))
    plus,minus = (1,1),(-1,-1)
    f11,f22 = [trace(1,e,1)*(inv*inv) for e in (minus,plus)]
    d2 = (trace(2,None,1)*(inv*inv)+(a*a+2*b*b+c*c)*inv*inv-2*(f11+f22)).exact_zeros(2)
    open_blocks,moments = [A],[A]
    weight = inv
    for n in (1,2,3):
        weight = weight*inv
        entries = [down_trace(t) if n==3 else trace(n,minus),trace(n,(-1,1)),trace(n,plus)]
        f = sym(*(p*weight for p in entries))
        corrections = [times(moments[i],open_blocks[n-i-1]) for i in range(n)]
        m = [[(f[i][k]-sum(y[i][k] for y in corrections)).exact_zeros(n)
              for k in range(2)] for i in range(2)]
        open_blocks.append(f)
        moments.append(m)
    return dict(L=L,x=x,m=moments,xv=P(d2.t[1:]),ring=L*L*L-trace(3)*(inv*inv*inv),
                local=local,a=alpha,gap=disc*inv,beta=beta)


def cold_node(i):
    t = 1/(CENTER+WIDTH*hot.roots(N)[i])
    z = ingredients(t)
    panels = schur(z,point("2"),ONE,"outside")
    parts = [panels[k].t[3 if k=="det" else 0:] for k in hot.LABELS]
    parts += [z["ring"].t,[z["a"]],[z["local"]["a4"]]]
    demand(tuple(map(len,parts))==SIZES,"node width")
    return [v for row in parts for v in row]


def encode(i):
    row = cold_node(i) if i<N else hot_node((DELTA,i-N))
    return [[v.lo,v.hi] for v in row]


def generate(workers):
    src = provenance(MODULES)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = []
        for i,row in enumerate(pool.map(encode,range(N+hot.NB)),1):
            rows.append(row)
            if i%16==0:
                print(i,"of",N+hot.NB,flush=True)
    demand(src["hashes"]==provenance(MODULES)["hashes"],"source drift")
    return dict(**src,workers=workers,delta=DELTA,cold_edges=EDGES[:2],hot_edges=EDGES[2:],
                N=N,degree=DEGREE,scale=S,labels=LABELS,sizes=SIZES,cold=rows[:N],hot=rows[N:])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=2)
    opt = parser.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    data = generate(opt.workers)
    opt.output.parent.mkdir(exist_ok=True,parents=True)
    with opt.output.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(data,stream,separators=(",",":"),allow_nan=False)
        stream.write("\n")
