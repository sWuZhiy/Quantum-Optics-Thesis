"""Continuous sign witnesses at specified temperatures and support fields."""
import argparse
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.optimize import brentq
from ft_tc_threshold_corridor import (CODE as PREV,FINE,COARSE,BPATH,FPATH,read_band,fit,nodes,
    verified,provenance,ints,Box,S,write,prove,excess,line,transform,demand)

CODE=(*PREV,"threshold_witness")
PATH=((.22,.059),(.25,.073),(.29,.089),(.32,.10),(.35,.110),(.38,.119))
POS={"slope":2,"gain":40,"shape":10000000}
NEG={"slope":600,"gain":90,"shape":10000000}


def p0(bands,d,k="P"):
    a=next(a for a in bands if a["bounds"][0]-1.e-12<=d<=a["bounds"][1]+1.e-12)
    return fit(a["steps"][-1]["raw"],k,a["bounds"])(d)


def interpolant(c,d,t):
    z=line(line(c,(d-.26)/.12,0),(t-.196)/.164,1)
    return ch.Chebyshev(excess(z,1.64),domain=(0.,1.64))


def cross(a,p):
    x=brentq(a.deriv(),0.,1.64,xtol=5.e-15)
    margin=x*a(x)-p
    demand(margin>0,"positive search")
    return x-.48*margin/a(x)


def values(r,w,base,positive):
    g=r.deriv()
    v=g(w)
    y=nodes(48,0.,1.)
    if positive:
        h=w*r(w)-base
        b=w*y
        diff=w-b
        s=g(b)-v
        j=0
    else:
        h=base-w*(r(w)+w*v)
        b=w+(1.64-w)*y
        diff=b-w
        s=v-g(b)
        v=-v
        j=-1
    diff[j]=1.
    s[j]=-g.deriv()(w)
    return v,h,s/diff


def profile(c,bands,panel,n,support=None):
    d1,t1,d2,t2=panel
    ds=nodes(n,d1,d2)
    if support is None:
        z=[cross(interpolant(c,d,t),p0(bands,d)) for d,t in zip(ds,nodes(n,t1,t2))]
        support=ch.Chebyshev(transform(np.array(z),0),domain=(d1,d2))
    vals=[values(interpolant(c,d,t),support(d),p0(bands,d),True)
          for d,t in zip(ds,nodes(n,t1,t2))]
    v,q,s=map(np.array,zip(*vals))
    return support,dict(slope=transform(v,0),gain=transform(q,0),shape=transform(transform(s,0),1))


def upper(c,bands,m,n):
    ds=nodes(m,.14,.151)
    ts=nodes(n,.058,.145)
    vals=[values(interpolant(c,d,t),p0(bands,d,'x'),p0(bands,d),False) for d in ds for t in ts]
    v,q,s=map(np.array,zip(*vals))
    def prep(a):
        a=a.reshape(len(ds),len(ts),-1).swapaxes(1,2)
        return transform(transform(a,0),2)
    return dict(slope=prep(v),gain=prep(q),shape=transform(prep(s),1))


def checks(c,budget):
    def one(v,scale):
        floor=(budget[scale]*S+10**9-1)//10**9
        def rule(a):
            if a[0].lo>floor:
                return 1,a[0].lo-floor
        return prove([Box(v)],rule)
    return {k:one(c[k],k) for k in budget}


def compare(c,v):
    return {k:float(np.sum(abs(a-np.pad(v[k],tuple((0,i-j)
        for i,j in zip(a.shape,v[k].shape)))))) for k,a in c.items()}


def run(folder):
    verified(FPATH)
    files=[BPATH,FPATH,FINE,COARSE]
    info=provenance(CODE,files)
    b=read_band()
    p=np.load(FINE)
    r=p["p12_4"]
    probes={"size":p["p11_4"],"filter":p["p12_3"],"grid":np.load(COARSE)["p12_4"]}
    pack={}
    records=[]
    for i,(a,h) in enumerate(zip(PATH,PATH[1:])):
        panel=(*a,*h)
        w,_=profile(r,b,panel,16)
        demand(min(w.coef[0]-np.sum(abs(w.coef[1:])),1.64-np.sum(abs(w.coef)))>0,"support")
        _,ref=profile(r,b,panel,36,w)
        drift={k:compare(ref,profile(v,b,panel,24,w)[1]) for k,v in {**probes,"order":r}.items()}
        u={k:ints(v) for k,v in ref.items()}
        proof=checks(u,POS)
        pack.update({str(i)+k:a for k,a in u.items()})
        records.append(dict(panel=panel,anchor=w.coef.tolist(),drifts=drift,proof=proof))
        print(panel,{k:a['min_slack']/S for k,a in proof.items()},drift["size"],flush=True)
    ref=upper(r,b,16,32)
    drift={k:compare(ref,upper(v,b,12,24)) for k,v in {**probes,"order":r}.items()}
    u={k:ints(v) for k,v in ref.items()}
    proof=checks(u,NEG)
    pack.update(u)
    print("upper",{k:a["min_slack"]/S for k,a in proof.items()},drift,flush=True)
    demand(info==provenance(CODE,files),"source drift")
    dest=folder/"witness.npz"
    with dest.open("xb") as f:
        np.savez_compressed(f,**pack)
    return dict(**provenance(CODE,[*files,dest]),passed=True,positive=records,
                upper=dict(proof=proof,drifts=drift),positive_budget=POS,negative_budget=NEG,
                scope="Quantized continuous support tests. Conditional on the pressure curve, "
                      "derivative, baseline and divided differences having the stated accuracy.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,run(dest.parent))
