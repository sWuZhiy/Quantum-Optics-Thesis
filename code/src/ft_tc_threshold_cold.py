"""Uniform low-temperature upper bound on |Q| via 6- and 7-site pressure brackets."""
import argparse
import os
if __name__=="__main__":
    for k in ("MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[k]="1"
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt
import numpy as np
import scipy
from scipy.linalg import eigh
from ft_tc_scale_field import provenance
from ft_tc_global_report import write
from ft_tc_enclosure import I,S
from ft_tc_open_trace import demand

CODE=("threshold_cold","global_report","scale_field","open_trace","enclosure")
D=25*2**16
A=D*1024
V=1<<27
W=1<<21
TAU=F(8,125)
DE=F(".032")
L,H=int(F(".14")*D),int(F(".38")*D)
END=5*D//4


def floor(a):
    return a.numerator//a.denominator


def target(d):
    z=F(2,5)-F(d,D)
    return F(13,5000)*z+F(43,1000)*z*z


@lru_cache(None)
def parts(n):
    i=np.arange(1<<n)
    count=np.array([int(t).bit_count() for t in i],np.int64)
    walls=count[i^((2*i)%len(i)+i//(len(i)//2))]
    flip=np.zeros((len(i),len(i)),np.int64)
    for j in range(n):
        flip[i,i^(1<<j)]=1
    return walls,count,flip


def matrix(n,d,h):
    # A is an integer multiple of 2D. Diagonal energy of the down state is zero.
    walls,pop,flip=parts(n)
    return np.diag((A*2//5)*walls+pop*(d*(A//D)))-flip*(h*(A//(2*D)))


def rootup(n):
    v=isqrt(n)
    return v+(v*v<n)


def bound6(d,h):
    m=matrix(6,d,h)
    evals,Q=eigh(m/A,driver="evd",check_finite=True)
    e=np.rint(evals*A).astype(np.int64)
    v=np.rint(Q*V).astype(np.int64)
    # Verify magnitude and ordering before any large products.
    demand(int(abs(v).max())<=V and int(abs(e).max())<=9*A and
           (e[1:]>=e[:-1]).all(),"proposal")
    gram=v.T@v-np.eye(64,dtype=np.int64)*V**2
    demand(int(abs(gram).max())<2**51,"Gram scale")
    r=F(int(abs(gram).sum(axis=1).max()),V**2)
    err=m@v-v*e
    res=F(int(abs(err).max())*64,A*V)
    demand(r<F(1,1000),"invertibility")
    # Courant-Fischer on the first or last columns. Using 2 for ||V||.
    defect=(r*F(int(e[-1]-e[0]),A)+2*res)/(1-r)
    pad=-floor(-A*defect)
    low=int(e[0])-pad
    next_low=int(e[1])-pad
    demand(next_low>low,"excitation")
    arg=-floor(F((next_low-low)*S,A)/TAU)
    tail=F(63,6)*TAU*F(I(arg).exp().hi,S)
    return low,next_low,pad,F(-7*low,6*A)+tail


def witness(d,h):
    # d,h are twice the midpoint indices. Floating point proposes one trial vector only.
    w,p,x=parts(7)
    m=np.diag(.4*w+(.5*d/D)*p)-(.25*h/D)*x
    a=eigh(m,subset_by_index=(0,0),driver="evr")[1][:,0]
    v=np.rint(a*W).astype(np.int64)
    demand(int(abs(v).max())<=W and int(v@v)>0,"trial")
    mass=int(v@v)
    return mass,int(v@(w*v)),int(v@(p*v)),int(v@(x@v))


def trial(q,d,h):
    mass,w,p,x=q
    return F(4*D*w+10*d*p-5*h*x,10*D*mass)


def run():
    info=provenance(CODE)
    vertices={}
    cells=[]
    def visit(l,r,i,j,depth):
        y=witness(l+r,i+j)
        cap=target(r)
        q=[]
        for a in (l,r):
            for b in (i,j):
                if (a,b) not in vertices:
                    vertices[a,b]=bound6(a,b)
                q.append(vertices[a,b][-1]+trial(y,a,b))
        if max(q)<cap:
            cells.append((l,r,i,j,*y,-floor(-max(q)*10**12)))
            return
        demand(depth<11 and (l+r)%2==(i+j)%2==0,"cold refinement")
        g,k=(l+r)//2,(i+j)//2
        for down,up in ((l,g),(g,r)):
            for low,high in ((i,k),(k,j)):
                visit(down,up,low,high,depth+1)
    demand(V*V*64<1<<63 and 18*A*V<1<<63 and 7*128*W*W<1<<63,
           "integer products fit")
    demand(TAU==2*DE and (1-DE/F(".94"))/(4*F("1.18"))>F(1,5),
           "cold field support")
    visit(L,H,0,END,0)
    demand(sum((r-l)*(j-i) for l,r,i,j,*_ in cells)==(H-L)*END,"area")
    ratio=max(F(z[-1],10**12)/target(z[1]) for z in cells)
    demand(ratio<1 and info==provenance(CODE),"margin and drift")
    print("cold",len(cells),len(vertices),float(ratio),flush=True)
    return dict(**info,passed=True,den=D,energy_unit=A,vector_scale=V,trial_scale=W,
                comparison_T=str(TAU),cold=str(DE),max_ratio=str(ratio),cells=cells,
                vertices=[[d,h,*q[:3]] for (d,h),q in vertices.items()],
                scipy=scipy.__version__,numpy=np.__version__,threads=1,
                scope="All d in [.14,.38], 0<T<=.032. Entropy bound; does not exclude a photon peak.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
