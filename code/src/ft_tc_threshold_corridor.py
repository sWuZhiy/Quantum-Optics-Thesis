"""Continuous latent-heat and jump comparisons, conditional on named surrogate errors."""
import argparse
import json
from pathlib import Path
from collections import Counter
import numpy as np
from numpy.polynomial import chebyshev as ch
from ft_tc_threshold_ritz import (CODE as PREV, MAIN, OUT, demand, excess, line,
                        provenance, sha, transform, verified, write)
from ft_tc_threshold_band import fit, CODE as BC, nodes
from ft_tc_threshold_boxes import Box, S, prove
from ft_tc_global_report import ROOT

CODE=tuple(dict.fromkeys((*BC,*PREV,"threshold_boxes","threshold_corridor")))
BPATH=OUT/"band/branch.json"
FPATH=MAIN/"fit.json"
FINE=MAIN/"fine_coeff.npz"
COARSE=MAIN/"coarse_coeff.npz"
PARTS={"all":(.032,.36),"trial":(.177,.177),"early":(.032,.145),"late":(.145,.36)}
TOL=dict(r0=5000000,g=2000,p=30000,q=1000)  # units 1e-9


def read_band():
    doc=json.loads(BPATH.read_bytes())
    demand(doc["passed"] and all(sha(ROOT/n)==s for n,s in doc["hashes"].items()),"branch")
    return doc["sections"]


def ratio(c):
    m,n,q=c.shape
    p=np.zeros((m,n-1,q))
    for j in range(m):
        for k in range(q):
            a=excess(c[j,:,k],1.64)
            p[j,:len(a),k]=a
    return p


def coord(c,axis,mid,rad):
    a=c.swapaxes(0,axis)
    b=np.zeros((1+len(a),*a.shape[1:]))
    b[:-1]+=mid*a
    b[1:]+=(rad/2)*a
    b[1]+=(rad/2)*a[0]
    b[:-2]+=(rad/2)*a[1:]
    return b.swapaxes(0,axis)


def polynomials(data):
    rr=ratio(data)
    pp=coord(rr,1,.82,.82)
    return dict(r0=line(rr,-1,1)[:,None,:],
            g=ch.chebder(rr,axis=1,scl=1/.82),p=pp,
            q=coord(ch.chebder(pp,axis=2,scl=1/.164),2,.196,.164))


def zero(bands,n):
    pts=nodes(n,.14,.38)
    u=np.full(len(pts),np.nan)
    for a in bands:
        l,h=a['bounds']
        mask=(pts>=l)&(pts<=h)
        u[mask]=fit(a['steps'][-1]['raw'],'P',(l,h))(pts[mask])
    demand(np.isfinite(u).all(),"branch coverage")
    return transform(u,0)


def restrict(p,ab,axis=2,mid=.196,rad=.164):
    a,b=ab
    if a==b:
        return np.expand_dims(line(p,(a-mid)/rad,axis),axis)
    m=p.shape[axis]
    y=ch.chebvander((nodes(m-1,a,b)-mid)/rad,m-1)
    w=transform(y,0)
    v=np.moveaxis(p,axis,0)
    return np.moveaxis((w@v.reshape(m,-1)).reshape(v.shape),0,axis)


def ints(arr):
    demand(np.isfinite(arr).all() and np.max(abs(arr))<7.9,"scale")
    return np.rint(arr*S).astype(np.int64)


def create(c,bands):
    poly=polynomials(c)
    p0=zero(bands,len(c)-1)
    z=ch.Chebyshev([.14,-.12])
    ref=(.0026*z+.043*z*z).coef
    allr=poly['r0'].copy()
    allr[0,0,0]-=.2
    rec={"all":ints(allr)}
    for k in ("trial","early","late"):
        b=PARTS[k]
        g=restrict(poly["g"],b)
        rec[k+"_g"]=ints(g)
        if k=="trial":
            rec["g0"]=ints(line(g,-1,1)[:,None,:])
        if k=="late":
            p=restrict(poly["p"],b)
            p[:,0,0]-=p0
            rec["late_p"]=ints(p)
        else:
            q=restrict(poly["q"],b)
            if k=="early":
                v=-q
                v[:len(ref),0,0]-=ref
                rec["early_v"]=ints(v)
            q[:len(ref),0,0]-=ref
            rec[k+"_q"]=ints(q)
    return rec


def budget(name):
    return (S*TOL[name]+10**9-1)//10**9


def replay(c):
    def execute(key,names,fn):
        ans=prove([Box(c[j]) for j in names],fn)
        counts=dict(Counter(w for w in ans["tree"] if w.isdigit()))
        print(key,counts,ans["depth"],ans["min_slack"]/S,flush=True)
        return ans
    def positive(key):
        def rule(v):
            m=v[0].lo-budget(key)
            if m>0:
                return 1,m
        return rule
    def rule(key):
        def accept(v):
            g,p=v[:2]
            b=max(g.lo,-g.hi)-budget("g")
            if b>0:
                return 1,b
            if key=="trial":
                b=p.lo-budget("q")
            elif key=="late":
                b=-p.hi-budget("p")
            else:
                b=-max(p.hi,v[2].hi)-budget("q")
            if b>0:
                return 2,b
        return accept
    r=dict(all=execute("all",["all"],positive("r0")),g0=execute("g0",["g0"],positive("g")))
    for key in ("trial","late","early"):
        suffix=["g","p"] if key=="late" else (["g","q"] if key=="trial" else ["g","q","v"])
        r[key]=execute(key,[key+"_"+s for s in suffix],rule(key))
    return r


def compare(a,b):
    r={}
    for name,x in a.items():
        y=b[name]
        pad=tuple((0,i-j) for i,j in zip(x.shape,y.shape,strict=True))
        delta=(x-np.pad(y,pad)).astype(float)/S
        r[name]=float(np.sum(np.abs(delta)))
    return r


def run(folder):
    verified(FPATH)
    info=provenance(CODE,[FPATH,BPATH,COARSE,FINE])
    bands=read_band()
    c=create(np.load(FINE)["p12_4"],bands)
    t=replay(c)
    drift={}
    for path,key in ((COARSE,"p12_4"),(FINE,"p11_4"),(FINE,"p12_3"),(FINE,"p10_3")):
        v=create(np.load(path)[key],bands)
        drift[path.stem+"_"+key]=compare(c,v)
        print(key,drift[path.stem+"_"+key],flush=True)
    demand(info==provenance(CODE,[FPATH,BPATH,COARSE,FINE]),"input drift")
    dest=folder/"corridor.npz"
    with dest.open("xb") as f:
        np.savez_compressed(f,**c)
    return dict(**provenance(CODE,[FPATH,BPATH,COARSE,FINE,dest]),passed=True,
                partitions=t,scale=S,budget_nanounits=TOL,domain=PARTS,diagnostics=drift,
                scope="Rigorous implications for stored integer polynomials. Physical pressure, "
                      "derivatives and reference jump have no certified error on this box.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,run(dest.parent))
