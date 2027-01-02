"""Tighten the infinite-chain zero-temperature optical baseline.

Positive vectors certify ring energies via componentwise comparisons. The
certificate can be replayed independently of the eigensolver and NumPy seed.
"""
import argparse
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import gzip
import json
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

import numpy as np
import scipy
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh

from ft_tc_descent_again_zero import (MODULES,DC,WIDTH,SLOPE,EDGE,demand,provenance,
    write,no_root,basis,count,determinant)
from ft_tc_scale_field import sha
from ft_tc_upper_join import verified

SOURCES=(*MODULES,"upper_join","descent_again_reference")
DS=(DC-WIDTH,DC+WIDTH)
FIELD=F(".65424")
L,H=F(".65385"),F(".65465")
MIN_M,MAX_M=F(".272756"),F(".27276")
REF=L*L*MIN_M
CEILING=H*H*MAX_M
N=16


class Orbit:
    """Dihedral representatives. Compare the original H v at all distinct rows."""
    def __init__(self,n):
        self.n=n
        a=np.arange(1<<n)
        r=a*0
        for j in range(n):
            r=2*r+((a>>j)&1)
        def rot(v):
            return ((v<<1)%(1<<n))+(v>>(n-1))
        # Compute orbit labels by exhaustive rotations of both orientations.
        b=a.copy()
        for v in (a,r):
            for _ in range(n):
                np.minimum(b,v,out=b)
                v=rot(v)
        reps,labels,weights=np.unique(b,return_inverse=True,return_counts=True)
        labels=labels.ravel()
        self.reps=[int(i) for i in reps]
        self.weight=[int(t) for t in weights]
        self.up=[i.bit_count() for i in self.reps]
        self.walls=[(i^rot(i)).bit_count() for i in self.reps]
        self.adj=[[int(labels[i^(1<<j)]) for j in range(n)] for i in self.reps]
        demand(self.reps[0]==0 and sum(self.weight)==1<<n,"orbits")

    def propose(self,d,h):
        dim=len(self.reps)
        z=np.sqrt(self.weight)
        row=np.repeat(np.arange(dim),self.n)
        col=np.ravel(self.adj)
        flip=coo_matrix((-float(h)/2*z[row]/z[col],(row,col)),shape=(dim,dim)).tocsr()
        mat=diags(.4*np.array(self.walls)+float(d)*np.array(self.up))+(flip+flip.T)*.5
        _,v=eigsh(mat,k=1,which="SA",v0=z*np.exp(-.5*np.array(self.up)),tol=1e-14,ncv=36)
        return [round(abs(float(x))*10**22) for x in v[:,0]/z]

    def action(self,v,d,h):
        demand(len(v)==len(self.reps) and all(type(t) is int and t>0 for t in v),"positive")
        den=lcm(5,d.denominator,2*h.denominator)
        a,b,c=2*den//5,int(d*den),int(h*den/2)
        return [(a*i+b*j)*t-c*sum(v[k] for k in adj)
                for i,j,t,adj in zip(self.walls,self.up,v,self.adj,strict=True)],den

    def energy(self,v,d,h):
        w,den=self.action(v,d,h)
        unit=10**13
        lo=min(x*unit//(den*t) for x,t in zip(w,v,strict=True))
        return F(lo,unit)

    def ray(self,v,d,h):
        w,den=self.action(v,d,h)
        num=sum(i*x*y for i,x,y in zip(self.weight,v,w,strict=True))
        norm=sum(i*x*x for i,x in zip(self.weight,v,strict=True))
        return F(num,den*norm)


def edges():
    # Use rational spacings so the chord error can be tested exactly.
    points=[]
    for sign,start,end in ((-1,L,F(".64")),(1,H,F(".68"))):
        x=[start]
        while sign*(end-x[-1])>0:
            t=FIELD+(x[-1]-FIELD)*F("1.46")
            x.append(end if sign*(t-end)>0 else F(round(t*10**7),10**7))
        points.append(sorted(x))
    return points


def tail():
    n=9
    d=DS[0]
    slope=-n*SLOPE
    demand(16*SLOPE**2>1 and count(n,d,F(3,4),slope*F(3,4),True)==0,"tail inertia")
    den=lcm(10,d.denominator,slope.denominator)
    return no_root(len(basis(n,True)),F(".68")**2,F(1),lambda x:
                   determinant(n,d,x,slope*x,den,True,False))


def solve(fetch):
    r=Orbit(N+2)
    v=fetch(r,DC,FIELD)
    a=Orbit(N+1)
    chain=Orbit(N)
    trials=[]
    demand(F(".64")**2<=EDGE<L*L<FIELD*FIELD<H*H<F(".68")**2,"joins")
    for d in DS:
        w=fetch(a,d,FIELD)
        lower=a.energy(w,d,FIELD)
        upper=r.ray(v,d,FIELD)
        m=F(((lower-upper)*10**12//(FIELD**2))-1,10**12)
        demand(m>MIN_M>SLOPE,"support")
        branches=[]
        for line in edges():
            values=[chain.energy(fetch(chain,d,h),d,h) for h in line]
            cost=[e/N+m*h*h for e,h in zip(values,line)]
            gaps=[min(x,y)-m*(h-l)**2/4 for x,y,l,h in zip(cost,cost[1:],line,line[1:])]
            demand(min(gaps)>0,"reference chord "+str((float(d),float(min(gaps)))))
            branches.append(dict(h=list(map(str,line)),lower=list(map(str,values)),
                                 chord=str(min(gaps))))
        # A separate upper test covers the retained field region.
        line=[L+(H-L)*j/4 for j in range(5)]
        vals=[chain.energy(fetch(chain,d,h),d,h) for h in line]
        gap=min(e/N+MAX_M*h*h for h,e in zip(line,vals))-MAX_M*(line[1]-line[0])**2/4
        demand(gap>0,"upper slope")
        trials.append(dict(d=str(d),energy17=str(lower),energy18=str(upper),m=str(m),
                           outside=branches,central=list(map(str,vals)),upper_gap=str(gap)))
        print(float(d),float(m),flush=True)
    return trials


def run(folder,replay):
    source=folder/"zero.json"
    info=provenance(SOURCES,[source])
    prior=verified(source)
    demand(prior["passed"] and list(map(F,prior["range_d"]))==list(DS) and
           F(prior["edge"])==EDGE and F(prior["m"])==SLOPE,"prior")
    name=folder/"positive.jsonl.gz"
    with gzip.open(name,"rt" if replay else "xt",encoding="ascii",newline="\n") as stream:
        def fetch(g,d,h):
            tag=[g.n,str(d),str(h)]
            if replay:
                a,v=json.loads(next(stream))
                demand(a==tag,"vector order")
            else:
                v=g.propose(d,h)
                stream.write(json.dumps([tag,v],separators=(",",":"))+"\n")
            return v
        rows=solve(fetch)
        if replay:
            demand(not stream.read(),"unused rays")
    out=dict(d=list(map(str,DS)),trial=str(FIELD),reference=[str(REF),str(CEILING)],
             support=list(map(str,(L,H))),rows=rows,tail=tail(),payload=sha(name))
    demand(info==provenance(SOURCES,[source]),"source drift")
    record=folder/"reference.json"
    if replay:
        data=verified(record)
        demand(data["passed"] and all(data[key]==v for key,v in out.items()),"replay")
    else:
        write(record,dict(**info,passed=True,**out,threads=1,numpy=np.__version__,
                          scipy=scipy.__version__,scope="All T=0 maxima. Positive vector certificate."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,required=True)
    p.add_argument("--replay",action="store_true")
    arg=p.parse_args()
    run(arg.folder.resolve(),arg.replay)
