"""Packed fixed-point matrix powers for two additional positive moments.

Use m-step componentwise rounding, with errors accumulated analytically.
Only the ten-site stage needs the full ten-spin pair orbit graph.
"""
from array import array
from fractions import Fraction as F
import argparse
import gzip
import json
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
from ft_tc_descent_again_zero import DC,BASE,demand,write,provenance
from ft_tc_descent_again_probe import MODULES
from ft_tc_scale_field import sha
from ft_tc_upper_join import verified

CODE=(*MODULES,"upper_join","threshold_exclude_powers")
BITS=172
Q=1<<BITS
SHIFT=2*BITS+2
LEVEL=1<<(BITS+1)
ORDER=94
DEPTH=340
DEN=8


def graph(n):
    """Polynomial slots after factoring the Hamming power of the field."""
    demand(1<=n<=10,"graph size")
    N=1<<n
    def rot(x):
        return (2*x)%N+x//(N//2)
    def orbit(x):
        y=int(format(x,f"0{n}b")[::-1],2)
        for _ in range(n):
            yield x
            yield y
            x,y=rot(x),rot(y)
    labels=array("i",[-1])*(N*N)
    orbits=list(map(lambda x:tuple(orbit(x)),range(N)))
    pairs=[]
    diag=[]
    for i in range(N):
        for j in range(i,N):
            if labels[N*i+j]>=0:
                continue
            k=len(pairs)
            pairs.append((i,j))
            for u,v in zip(orbits[i],orbits[j],strict=True):
                labels[u*N+v]=labels[v*N+u]=k
            if i==j:
                diag.append((k,len(set(orbits[i]))))
    demand(min(labels)>=0 and sum(v for _,v in diag)==N,"orbit coverage")
    diagonal=[(F(n-2*(i^rot(i)).bit_count(),5)-DC*(2*i.bit_count()-n)/2)/DEN for i in range(N)]
    rows=[]
    for i,j in pairs:
        a=diagonal[i]
        c=int(a*Q)
        demand(abs(c)+n*Q//(2*DEN)<Q and abs(a*Q-c)<1,"fixed row budget")
        lower=[]
        upper=[]
        for k in range(n):
            t=i^(1<<k)
            group=lower if (t^j).bit_count()<(i^j).bit_count() else upper
            group.append(labels[t*N+j])
        rows.append((c,lower,upper))
    return rows,diag


def pattern(k):
    unit=((1<<(SHIFT*(k+1)))-1)//((1<<SHIFT)-1)
    anchor=unit*LEVEL
    return (anchor<<BITS),anchor,((2*LEVEL-1)*unit)


def compute(n,depth=DEPTH,order=ORDER,verbose=False):
    rows,diag=graph(n)
    v=[0]*len(rows)
    for i,_ in diag:
        v[i]=Q
    table=[[] for j in range(order+1)]
    demand((2*LEVEL)*Q==1<<SHIFT and DEN==8 and DEPTH<Q//100,"pack width")
    # On each lane round towards minus infinity. The offset at every
    # retained index keeps the signed product away from digit boundaries.
    for m in range(depth+1):
        k=min(m//2,order)
        if m:
            add,sub,mask=pattern(k)
            v=[(((add+a*v[i]+((sum(v[t] for t in lower)
                  +(sum(v[t] for t in upper)<<SHIFT))<<(BITS-4)))>>BITS)&mask)-sub
               for i,(a,lower,upper) in enumerate(rows)]
        total=sum(v[i]*mult for i,mult in diag)
        half=1<<(SHIFT-1)
        for j in range(k+1):
            c=(total+half)%(2*half)-half
            demand(abs(c)<(1<<n)*(2*Q),"trace width")
            table[j].append(c)
            total=(total-c)>>SHIFT
        demand(total==0,"unpacked trace")
        if verbose and m%40==0:
            print(n,m,len(rows),flush=True)
    return table


def uncertainty(n,m):
    # Max-norm input error at most 1, times <1/Q diagonal rounding
    # plus <1/Q fixed-point truncation in each step, then sum 2^n rows.
    return 2*(1<<n)*m


def generate(folder,n):
    folder.mkdir(exist_ok=True,parents=True)
    info=provenance(CODE)
    powers=compute(n,verbose=True)
    path=folder/f"powers{n}.json.gz"
    with gzip.open(path,"xt",encoding="ascii",newline="\n") as stream:
        json.dump(powers,stream,separators=(",",":"))
        stream.write("\n")
    demand(info==provenance(CODE),"source drift")
    write(folder/f"powers{n}.json",dict(**info,passed=True,bits=BITS,n=n,depth=DEPTH,
          order=ORDER,normalization=DEN,delta=str(DC),payload=sha(path),threads=1,
          error="integer trace coefficient radius 2^(n+1) * m at total degree m"))


def read(folder,n):
    path=folder/f"powers{n}.json.gz"
    meta=folder/f"powers{n}.json"
    record=verified(meta)
    demand(record["passed"] and record["payload"]==sha(path) and
           [record[k] for k in ("n","bits","depth","order","normalization","delta")]==
           [n,BITS,DEPTH,ORDER,DEN,str(DC)],"identity")
    with gzip.open(path,"rt",encoding="ascii") as stream:
        table=json.load(stream)
    demand(len(table)==ORDER+1 and all(len(t)==DEPTH+1-2*k for k,t in enumerate(table)),
           "power table dimensions")
    return table,[path,meta]


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folder",type=Path,required=True)
    ap.add_argument("--n",type=int,nargs="+",choices=(9,10),default=[9,10])
    args=ap.parse_args()
    for n in args.n:
        generate(args.folder.resolve(),n)
