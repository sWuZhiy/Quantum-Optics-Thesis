"""Scaled short-chain traces and Schur polynomials down to beta=0."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import factorial
from pathlib import Path
from typing import NamedTuple

from ft_tc_enclosure import I, S, ZERO, ONE
from ft_tc_global import P, exponential, sym, times
from ft_tc_open_trace import XMAX, characteristic, demand
from ft_tc_rectangle_nodes import roots
from ft_tc_scale_field import point, power, provenance
from ft_tc_upper_bounds import enclose


DEN = 4000
DEPTH = 340
DELTA = "0.3985"
MODULES = ("strong_window_nodes","enclosure","global","open_trace","rectangle_nodes",
           "scale_field","upper_bounds","bridge_thermal","global_report")


class Band(NamedTuple):
    label: str
    b0: str
    b1: str
    n: int
    degree: int
    mode: str
    end: str
    schur: str
    rho: str

    def geometry(self):
        a,b = enclose(self.b0),enclose(self.b1)
        return (a+b)/2,(b-a)/2


PANELS = {
    "cold":Band(DELTA,"20/3","50/3",256,42,"shift","1.6",".30","2.6"),
    "root":Band(DELTA,"5","20/3",64,32,"root","1.6",".50","4"),
    "warm":Band(DELTA,"5/2","5",128,30,"warm","1.6",".60","2"),
    "hot":Band(DELTA,"0","5/2",128,28,"hot","1.2",".50","2"),
    "neighbor":Band("0.3995","500/71","50/3",256,42,"shift","1.6",".30","2.6"),
    "neighbor-root":Band("0.3995","20/3","500/71",64,32,"root","1.6",".30","16"),
}
LABELS = ("W","shift","trace","det","ring","z","f")


def settings(label):
    demand(label in (DELTA,"0.3995"),"unknown field")
    return tuple(map(point,(".006",".004",".000038") if label==DELTA else
                           (".00325",".0016",".0000152")))


@lru_cache(None)
def trace_table(label,n,ends,degree):
    """Integer power sums after subtracting the all-down energy per bond."""
    d = F(label)
    demand(label in (DELTA,"0.3995") and 1<=n<=3,"model")
    energies = []
    for state in range(1<<n):
        spins = [2*((state>>k)&1)-1 for k in range(n)]
        seq = [ends[0],*spins,ends[1]] if ends else [*spins,spins[0]]
        broken = sum(int(a!=b) for a,b in zip(seq,seq[1:]))
        high = state.bit_count()+(F(2+sum(ends),4) if ends else 0)
        e = F(2,5)*broken+d*high
        demand(0<=e<=F("2.4") and (e*DEN).denominator==1,"diagonal bound")
        energies.append(-int(e*DEN))
    rows,det = characteristic(energies,DEN//2,n)
    links = [(i,j,-v) for i,row in enumerate(det) if i
             for j,v in enumerate(row) if v and j<degree]
    for k in range(len(rows),DEPTH+1):
        row = [0]*min(degree,k//2+1)
        for i,j,c in links:
            for l,p in enumerate(rows[k-i][:len(row)-j],j):
                row[l] += c*p
        rows.append(row)
    out = []
    scale = 1
    for row in rows:
        out.append([(v*S//scale,-(-v*S//scale)) for v in row[:degree]])
        scale *= DEN
    return out


def trace(label,beta,kappa,n,ends,degree):
    """Taylor polynomial in y, with beta*h = kappa*sqrt(y)."""
    demand(0<=beta.lo<=beta.hi<=17*S and 0<kappa.lo<=kappa.hi<=17*S,"temperature")
    demand(DEPTH==340 and 16*67**341*S<factorial(341),"moment tail")
    table = trace_table(label,n,ends,degree)
    out = []
    factor = ONE
    for j in range(degree):
        # Horner in beta begins only after the 2j powers supplied by flips.
        lo,hi = table[-1][j]
        for m in range(DEPTH,2*j,-1):
            u,v = table[m-1][j]
            lo = u+lo*(beta.lo if lo>=0 else beta.hi)//(m*S)
            hi = v-(-hi*(beta.hi if hi>=0 else beta.lo)//(m*S))
        z = I(lo,hi)*factor+I(-1,1)
        demand(z.hi>=0,"positive path coefficient")
        out.append(I(max(0,z.lo),z.hi))
        factor = factor*kappa*kappa/((2*j+1)*(2*j+2))
    # Freezing every diagonal factor at one dominates all real Dyson words.
    arg = n*kappa/2
    tail = (1<<n)*power(arg,2*degree)/factorial(2*degree)
    rate = arg*arg*XMAX/((2*degree+1)*(2*degree+2))
    demand(rate.hi<S,"field tail")
    return P([*out,I(0,(tail/(1-rate)).hi)])


def ingredients(label,beta,kappa,degree):
    d = point(label)
    w,v = (-beta*(point(".4")+d/2)).exp(),(-beta*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    inv = 2/(1+v+disc)
    gap = disc*inv
    x = P([ZERO,ONE]+[ZERO]*(degree-1))
    A = sym(*(x*0+z*inv for z in (ONE,w,v)))
    def tr(n,ends=None,extra=0):
        return trace(label,beta,kappa,n,ends,degree+extra)
    minus,plus = (-1,-1),(1,1)
    u = tr(2,None,1)+1+2*w*w+v*v-2*(tr(1,minus,1)+tr(1,plus,1))
    u = (u*(inv*inv)).exact_zeros(2)
    blocks,ms = [A],[A]
    factor = inv
    for n in (1,2,3):
        factor = factor*inv
        f = sym(*(tr(n,e)*factor for e in (minus,(-1,1),plus)))
        terms = [times(ms[i],blocks[n-i-1]) for i in range(n)]
        ms.append([[(f[i][j]-sum(a[i][j] for a in terms)).exact_zeros(n)
                    for j in range(2)] for i in range(2)])
        blocks.append(f)
    # Derivative of the unit Perron root: tr(Pi M1'), Pi=(A-rho I)/gap.
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*ms[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    return dict(z=z,x=x,u=P(u.t[1:]),m=ms,ring=tr(3)*power(inv,3),gap=gap)


def matrices(row,L,q,c):
    theta = row["x"]*c
    W = 2*q*L-row["x"]*(q*q)-row["u"]
    y = L-theta
    y2 = y*y
    t2 = theta*theta
    def entry(i,j):
        a,p,u,v = [m[i][j] for m in row["m"]]
        C = y2*((L if i==j else 0)-a)-(L-2*theta)*p-u
        return W*C-2*q*(v-2*theta*u+t2*p)
    a,b,d = entry(0,0),entry(0,1),entry(1,1)
    return dict(W=W,shift=y,trace=a+d,det=a*d-b*b)


def fields(row,beta,q,c,shifted,label=DELTA):
    y,z = row["x"],row["z"]
    L = exponential(z,len(y.t)-1)
    out = matrices(row,L,q,c)
    det = out["det"].exact_zeros(2)
    f = det.t[2]/(4*q*q*row["gap"])
    gain = ZERO
    if shifted:
        _,slope,offset = settings(label)
        gain = slope*(-f-beta*offset)
        L = L*(1+y*gain)
        out = matrices(row,L,q,c)
        det = out["det"].exact_zeros(1)
        demand(not (det.t[1]-4*q*q*row["gap"]*gain).sign(),"linear coefficient")
    out["det"] = P(det.t[1 if shifted else 2:])
    out["ring"] = L*L*L-row["ring"]
    return out,z,f


def node(spec,beta):
    k = point("3") if spec.mode=="hot" else beta
    data = ingredients(spec.label,beta,k,spec.degree)
    if spec.mode=="shift":
        q,c = beta*point(".24"),beta*point(".19")
    elif spec.mode=="root":
        q,c = point("2"),ONE
    else:
        q,c = point("1.35"),point(".65")
    out,z,f = fields(data,beta,q,c,spec.mode=="shift",spec.label)
    return out,z,f


def encode(spec,i):
    mid,r = spec.geometry()
    out,z,f = node(spec,mid+r*roots(spec.n)[i])
    values = [v for name in LABELS[:-2] for v in out[name].t]+[z,f]
    return [[v.lo,v.hi] for v in values]


def generate(name,path):
    spec = PANELS[name]
    data = provenance(MODULES)
    rows = []
    for i in range(spec.n):
        rows.append(encode(spec,i))
        if (i+1)%32==0:
            print(name,i+1,"of",spec.n,flush=True)
    demand(data["hashes"]==provenance(MODULES)["hashes"],"source drift")
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(dict(**data,spec=spec._asdict(),depth=DEPTH,scale=S,labels=LABELS,
                       rows=rows),stream,separators=(",",":"))
        stream.write("\n")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("panels",choices=list(PANELS),nargs="+")
    args = cli.parse_args()
    for name in args.panels:
        path = args.output/("window-"+name+".json")
        if path.exists():
            raise FileExistsError(path)
        generate(name,path)
