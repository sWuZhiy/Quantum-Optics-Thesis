"""Separate worker for the d=.40026 finite-field anchor, using centered energies."""
import argparse
from fractions import Fraction as F
import gzip
import json
import os
from pathlib import Path
import platform

from ft_tc_crossing_strip_hot import (BASE, SOURCES, TAGS, Band, S, I, ONE, ZERO, sym, times,
                                      P, roots, point, power, digest, demand, fields, now, XMAX)
from ft_tc_open_trace import frac, exp_moments

SPEC = Band("0.40026","6","50/3",256,44,"edge","1.6",".30","2.5")
MODULES = (*SOURCES,"crossing_strip_fold_grid")


def segment(beta,n,ends=None,extra=0):
    """Subtract 1.201, apply the existing 220th-order routine at h/2, then restore both."""
    degree = SPEC.degree+extra
    b = F(beta.lo*10**24//S,10**24)
    z = F('1.201')
    diag = []
    for i in range(1<<n):
        seq = [int(bool(i&(1<<j))) for j in range(n)]
        chain = [ends[0],*seq,ends[1]] if ends else seq+[seq[0]]
        e = F(SPEC.label)*sum(seq)+F(2,5)*sum(x!=y for x,y in zip(chain,chain[1:]))
        if ends:
            e += F(SPEC.label)*sum(ends)/2
        demand(0<=e<=2*z,"polarization shift")
        diag.append((z-e)*b)
    vals = exp_moments(diag,b/4,n,degree)
    # Return Tr exp[-b*(H-z)] to Tr exp[-beta*H], order by order.
    central = frac(b)
    err = I((beta-central).mag())*frac(2*z)
    gain = (-central*frac(z)+I(-err.hi,err.hi)).exp()
    ratio = 2*beta/central
    y = []
    for v in vals:
        demand(v.hi>=0,"trace positivity")
        y.append(I(max(v.lo,0),v.hi)*gain)
        gain *= ratio*ratio
    t = beta*n/2
    factor = ONE*(1<<n)
    for j in range(1,2*degree+1):
        factor = factor*t/j
    rate = t*t*XMAX/((2*degree+1)*(2*degree+2))
    demand(rate.hi<S,"Dyson bound")
    return P([*y,I(0,(factor/(1-rate)).hi)])


def node(i):
    center,r = SPEC.geometry()
    b = center+r*roots(SPEC.n)[i]
    demand(6*S<=b.lo<=b.hi<=17*S and SPEC.label=="0.40026","node domain")
    d = point(SPEC.label)
    w,v = (-b*(point('.4')+d/2)).exp(),(-b*d).exp()
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    u = 2/(1+v+disc)
    gap = disc*u
    x = P([ZERO,ONE]+[ZERO]*(SPEC.degree-1))
    A = sym(*[x*0+a*u for a in (ONE,w,v)])
    top = (segment(b,2,None,1)-2*(segment(b,1,(0,0),1)+segment(b,1,(1,1),1))
           +1+2*w*w+v*v)
    dyn = (top*(u*u)).exact_zeros(2)
    total,active = [A],[A]
    for n in range(1,4):
        m = sym(*[segment(b,n,e)*power(u,n+1) for e in ((0,0),(0,1),(1,1))])
        removed = [times(active[j],total[n-j-1]) for j in range(n)]
        active.append([[(m[i][j]-sum(t[i][j] for t in removed)).exact_zeros(n)
                        for j in range(2)] for i in range(2)])
        total.append(m)
    z = sum((A[i][j].t[0]+(gap-1 if i==j else 0))*active[1][i][j].t[1]
            for i in range(2) for j in range(2))/gap
    row = dict(z=z,x=x,u=P(dyn.t[1:]),m=active,ring=segment(b,3)*power(u,3),gap=gap)
    polys,z,f = fields(row,b,b*point(".24"),b*point(".19"),False)
    return [[v.lo,v.hi] for v in [v for key in TAGS for v in polys[key].t]+[z,f]]


def hashes():
    names = ["ft_tc_"+name+".py" for name in MODULES]
    return {"code/src/"+n:digest(Path(__file__).resolve().with_name(n)) for n in names}


def run(folder):
    folder.mkdir(exist_ok=True,parents=True)
    status,grid = folder/"status.json",folder/"grid.jsonl.gz"
    if status.exists() or grid.exists():
        raise FileExistsError(folder)
    info = dict(base=BASE,python=platform.python_version(),seed=None,J="-0.2",omega="1",
                pid=os.getpid(),scale=S,spec=SPEC._asdict(),hashes=hashes(),start=now(),
                phase="running",complete=0,exit=None)
    def save():
        status.write_text(json.dumps(info,indent=2)+"\n",encoding="ascii",newline="\n")
    save()
    try:
        with gzip.open(grid,"xt",encoding="ascii",newline="\n",compresslevel=3) as stream:
            for j in range(SPEC.n):
                stream.write(json.dumps([j,node(j)],separators=(",",":"))+"\n")
                info["complete"] += 1
                if j%8==0:
                    print(j+1,SPEC.n,flush=True)
                    save()
        demand(info["hashes"]==hashes(),"source drift")
        info.update(end=now(),exit=0,phase="complete",sha256=digest(grid))
    except BaseException:
        info.update(end=now(),exit=1,phase="failed")
        raise
    finally:
        save()


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    run(cli.parse_args().output)
