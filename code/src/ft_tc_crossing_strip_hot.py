"""Scheduled, single-process Schur interpolation for the hot longitudinal strip."""
import argparse
import gzip
import hashlib
import json
import os
import platform
from datetime import datetime, timezone
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path

from ft_tc_enclosure import I, S, ONE, ZERO
from ft_tc_global import P, sym, times
from ft_tc_open_trace import XMAX, characteristic, demand
from ft_tc_rectangle_nodes import roots
from ft_tc_scale_field import point, power
from ft_tc_strong_window_nodes import Band, fields

BASE = "a45f41dfe9b1105a43522dcf8dd4f56da04bcb69"
TAGS = ("W","shift","trace","det","ring")
DEGREE = 180
SOURCES = ("crossing_strip_hot","strong_window_nodes","enclosure","global","open_trace",
           "rectangle_nodes","scale_field","upper_bounds","sextic_box","bridge_thermal",
           "global_report","rectangle","scale_coeff","upper_join","bridge_hot",
           "independent_rings","upper","upper_interp","upper_nodes","upper_core")
LABELS = ("0.3975","0.398","0.3985","0.399","0.3995","0.4","0.4005")


def panels():
    return [Band(d,"0","5/2",64,28,"hot","1.2",".50","2") for d in LABELS]+[
            Band(d,"5/2","16/3",128,34,"warm","1.6",".60","2") for d in LABELS]


@lru_cache(maxsize=14)
def coefficients(label,n,boundary,k):
    """Integer moments of the short segment with the aligned energy removed."""
    d = F(label)
    unit = 4000
    def diagonal(word):
        s = [int(bool(word & (1<<i))) for i in range(n)]
        fixed = boundary is not None
        chain = [boundary[0],*s,boundary[1]] if fixed else s+[s[0]]
        occupation = sum(s)+(F(sum(boundary),2) if fixed else 0)
        energy = d*occupation+F(2,5)*sum(a!=b for a,b in zip(chain,chain[1:]))
        demand(0<=energy<=F("2.41") and (energy*unit).denominator==1,"diagonal")
        return -int(energy*unit)
    rows,det = characteristic([diagonal(i) for i in range(1<<n)],unit//2,n)
    rec = [(r,j,-v) for r,row in enumerate(det) if r for j,v in enumerate(row) if v]
    for m in range(len(rows),DEGREE+1):
        vals = [0]*min(k,m//2+1)
        for r,j,b in rec:
            old = rows[m-r]
            for i,x in enumerate(old[:len(vals)-j]):
                vals[i+j] += b*x
        rows.append(vals)
    scales = [unit**m for m in range(DEGREE+1)]
    return [[(row[i]*S//u,-(-row[i]*S//u)) for row,u in zip(rows[2*i:],scales[2*i:])]
            for i in range(k)]


def trace(spec,beta,hscale,n,boundary,extra=0):
    """Coefficient-wise Horner evaluation. Every flip contributes hscale/2."""
    k = spec.degree+extra
    terms = []
    prefactor = ONE
    for i,entry in enumerate(coefficients(spec.label,n,boundary,k)):
        a,b = entry[-1]
        for m,(p,q) in enumerate(reversed(entry[:-1])):
            z = (DEGREE-m)*S
            a = p+a*(beta.lo if a>=0 else beta.hi)//z
            b = q-(-b*(beta.hi if b>=0 else beta.lo)//z)
        v = prefactor*I(a,b)+I(-1,1)
        demand(v.hi>=0,"trace coefficient")
        terms.append(I(max(v.lo,0),v.hi))
        prefactor = prefactor*hscale*hscale/((2*i+1)*(2*i+2))
    u = n*hscale/2
    ratio = u*u*XMAX/((2*k+1)*(2*k+2))
    demand(ratio.hi<S and 0<k<=DEGREE//2,"Dyson tail")
    last = (1<<n)*power(u,2*k)/factorial(2*k)/(1-ratio)
    return P([*terms,I(0,last.hi)])


def node(spec,i):
    center,r = spec.geometry()
    b = center+r*roots(spec.n)[i]
    hscale = point("3") if spec.mode=="hot" else b
    demand(spec in panels() and 0<b.lo<=b.hi<=point("5.34").lo and
           hscale.hi<=point("5.34").lo and DEGREE==180 and
           16*21**181*S<factorial(181),"Taylor budget")
    d = point(spec.label)
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    u = 2/(1+v+disc)
    gap = disc*u
    x = P([ZERO,ONE]+[ZERO]*(spec.degree-1))
    A = sym(*[x*0+a*u for a in (ONE,w,v)])
    def segment(n,i=None,j=None,extra=0):
        return trace(spec,b,hscale,n,(i,j) if i is not None else None,extra)
    top = segment(2,extra=1)-2*(segment(1,0,0,1)+segment(1,1,1,1))+1+2*w*w+v*v
    dyn = (top*(u*u)).exact_zeros(2)
    total,active = [A],[A]
    for n in range(1,4):
        m = sym(*[segment(n,i,j)*power(u,n+1) for i,j in ((0,0),(0,1),(1,1))])
        removed = [times(active[j],total[n-j-1]) for j in range(n)]
        active.append([[(m[i][j]-sum(t[i][j] for t in removed)).exact_zeros(n)
                        for j in range(2)] for i in range(2)])
        total.append(m)
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*active[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    row = dict(z=z,x=x,u=P(dyn.t[1:]),m=active,ring=segment(3)*power(u,3),gap=gap)
    polys,z,f = fields(row,b,point("1.35"),point(".65"),False)
    values = [v for key in TAGS for v in polys[key].t]+[z,f]
    return [[v.lo,v.hi] for v in values]


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def sources():
    names = ["ft_tc_"+name+".py" for name in SOURCES]
    return {"code/src/"+n:digest(Path(__file__).resolve().with_name(n)) for n in names}


def now():
    return datetime.now(timezone.utc).isoformat()


def run(folder):
    folder.mkdir(parents=True,exist_ok=True)
    status = folder/"status.json"
    raw = folder/"grid.jsonl.gz"
    if status.exists() or raw.exists():
        raise FileExistsError(folder)
    meta = dict(base=BASE,python=platform.python_version(),seed=None,J="-0.2",omega="1",
                scale=S,degree=DEGREE,hashes=sources(),panels=[s._asdict() for s in panels()],
                pid=os.getpid(),start=now(),phase="running",complete=0,exit=None)
    def save():
        status.write_text(json.dumps(meta,indent=2)+"\n",encoding="ascii",newline="\n")
    save()
    try:
        with gzip.open(raw,"xt",encoding="ascii",newline="\n",compresslevel=3) as stream:
            for j,spec in enumerate(panels()):
                for i in range(spec.n):
                    stream.write(json.dumps([j,i,node(spec,i)],separators=(",",":"))+"\n")
                    meta["complete"] += 1
                    if i%16==15:
                        print(j,spec.label,spec.mode,i+1,spec.n,flush=True)
                        save()
        demand(meta["hashes"]==sources(),"source drift")
        meta.update(phase="complete",end=now(),exit=0,sha256=digest(raw))
    except BaseException:
        meta.update(phase="failed",end=now(),exit=1)
        raise
    finally:
        save()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    run(cli.parse_args().output)
