"""Deterministic stepwise enclosure of thermal transfer data at longitudinal nodes."""
import argparse
from fractions import Fraction as F
import gzip
import json
import os
from pathlib import Path
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"

from ft_tc_threshold_exclude_powers import (CODE as PACKED,DC,BITS,Q,SHIFT,LEVEL,DEN,
    graph,pattern,uncertainty,sha,provenance,verified,demand,write)
from ft_tc_descent_again_probe import (Point,ONE,S,ip,fmt,coeffs,radius,ORDER,DEPTH,power)
from ft_tc_descent_again_long import column

CODE=(*PACKED,"descent_again_long","threshold_exclude_grid")
D0=F(".145")
STEP=F(".00075")
D=tuple(D0+STEP*j for j in range(9))
N=8


def trace_table(n,d,depth=DEPTH,order=ORDER):
    demand(1<=n<=N and F(".142")<=d<=F(".153"),"longitudinal range")
    rows,diag=graph(n)
    def denoms(field):
        return [int(((F(n-2*k,5)-field*(2*i-n)/2)/DEN)*Q)
                for k in range(n+1) for i in range(n+1)]
    orig=denoms(DC)
    demand(len(set(orig))==len(orig),"original labels")
    new=dict(zip(orig,denoms(d),strict=True))
    rows=[(new[a],lo,hi) for a,lo,hi in rows]
    demand(max(abs(a) for a,_,_ in rows)+n*Q//(2*DEN)<Q,"normalized operator")
    v=[0]*len(rows)
    for i,_ in diag:
        v[i]=Q
    table=[[] for j in range(order+1)]
    demand((2*LEVEL)*Q==1<<SHIFT and DEN==8,"digits")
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
        demand(total==0,"trace")
    return table


def generate(folder,index):
    d=D[index]
    folder.mkdir(exist_ok=True,parents=True)
    info=provenance(CODE)
    dest=folder/f"node{index}.jsonl.gz"
    with gzip.open(dest,"xt",encoding="ascii",newline="\n") as stream:
        for n in range(1,N+1):
            table=trace_table(n,d)
            stream.write(json.dumps(table,separators=(",",":"))+"\n")
    demand(info==provenance(CODE),"source drift")
    write(folder/f"node{index}.json",dict(**info,passed=True,bits=BITS,depth=DEPTH,order=ORDER,
          n=N,delta=str(d),threads=1,payload=sha(dest),
          error="normalized trace integer coefficient error <= m*2^(n+1) at degree m"))
    print(index,float(d),flush=True)


def read(folder,index):
    payload=folder/f"node{index}.jsonl.gz"
    meta=folder/f"node{index}.json"
    row=verified(meta)
    demand(row["passed"] and row["payload"]==sha(payload) and
           [row[k] for k in ("bits","depth","order","n","delta")]==
           [BITS,DEPTH,ORDER,N,str(D[index])],"grid identity")
    tables=[]
    with gzip.open(payload,"rt",encoding="ascii") as src:
        for n,line in enumerate(src,1):
            raw=json.loads(line)
            table=[]
            demand(len(raw)==ORDER+1,"degree")
            for j,col in enumerate(raw):
                demand(len(col)==DEPTH-2*j+1,"power length")
                series=[]
                for m,v in enumerate(col,2*j):
                    mult=S*DEN**m
                    e=uncertainty(n,m)
                    series.append((((v-e)*mult)//Q,-(-((v+e)*mult)//Q)))
                table.append(series)
            tables.append(table)
    demand(len(tables)==N,"rings")
    return tables,[payload,meta]


def normal(b,d):
    # Ground-normalized pressure and entropy multiplied by T.
    a=ip(d+F(".8"))
    beta=ip(b)
    w=(-a*beta).exp()
    v=(-beta*ip(d)).exp()
    disc=((1-v)*(1-v)+4*w).sqrt()
    u=2*w/(1-v+disc)
    lam=(1+u)*(beta*ip(F(".2")+d/2)).exp()
    # log(1+u) via the atanh expansion. The residual is positive.
    y=u/(2+u)
    demand(0<=y.lo<=y.hi<S//2,"log range")
    r=y
    t=r
    for k in range(1,32):
        r*=y*y
        t+=r/(2*k+1)
    from ft_tc_descent_again_probe import I
    value=(t*2+I(0,(4*r*y*y/65).hi))/beta
    der=(-ip(d)*v+((1-v)*ip(d)*v-2*a*w)/disc)/(2*(1+u))
    return lam,value,value-der,(v-u)/(1+u)


class Node(Point):
    def __init__(self,tables,index,b):
        self.d=D[index]
        self.b=b
        self.i=index
        self.edge=radius(b)
        self.lam,self.normal,self.heat,self.rho=normal(b,self.d)
        from math import factorial
        demand(0<b<=11 and self.d<=F(".151"),"grid")
        if b<=8:
            demand(nmax(b,self.d)<50 and (2<<N)*50**(DEPTH+1)*S<factorial(DEPTH+1),
                   "power tail")
            self.lines=[coeffs(raw,n,b,self.edge,self.lam) for n,raw in enumerate(tables,1)]
        else:
            demand(self.edge==1,"outer cutoff")
            self.lines=[cold(raw,n,b,self.lam) for n,raw in enumerate(tables,1)]


def nmax(b,d):
    return N*(b*(F(".2")+d/2)+4)


def cold(raw,n,b,lam):
    # For d>.15 the original .775 row budget can be exceeded. Inflate the
    # Cauchy remainder by a separately verified amount before division.
    import math
    from ft_tc_descent_again_probe import I
    a=column(raw,n,b,lam)[0]
    radius=F(".777")*n*b
    demand(2*radius<DEPTH+2 and D[-1]/2+F(".7")<F(".777"),"field radius")
    error=ip((2<<n)*radius**(DEPTH+1)/math.factorial(DEPTH+1))/power(lam,n)
    return [I(max(0,v.lo-error.hi),v.hi+error.hi) for v in a]


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--folder",type=Path,required=True)
    ap.add_argument("--index",type=int,nargs="+",default=[0,4,8,2,6,1,3,5,7])
    args=ap.parse_args()
    for index in args.index:
        generate(args.folder.resolve(),index)
