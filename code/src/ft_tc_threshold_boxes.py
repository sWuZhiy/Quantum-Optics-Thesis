"""Integer Chebyshev enclosures for quantized surrogates and strict perturbation tests."""
from functools import lru_cache
from math import ceil
import numpy as np
from ft_tc_open_trace import demand

S=1<<47
BITS=35
BASE=1<<17
CUT=3.e-10


def l1(a):
    return int(abs(a).sum())


def nearest(num,den):
    return (2*num+den)//(2*den)


@lru_cache(maxsize=1200)
def half(size,side):
    """Scaled coefficient map T_j((t+side)/2); nearest integer with ties upward."""
    demand(side in (-1,1) and 1<=size<=100,"axis geometry")
    rows=[[1]]
    if size>1:
        rows.append([side,1])
    for n in range(1,size-1):
        # common denominator 2**(n+1); 2*t*T_0=2*T_1.
        a=[0]*(n+2)
        for j,v in enumerate(rows[-1]):
            a[j]+=2*side*v
            a[j+1]+=v
            a[abs(j-1)]+=v
        for j,v in enumerate(rows[-2]):
            a[j]-=4*v
        rows.append(a)
    out=np.zeros((size,size),np.int64)
    for i,a in enumerate(rows):
        out[:i+1,i]=[nearest(v<<BITS,1<<i) for v in a]
    demand(int(np.max(abs(out)))<=2<<BITS,"matrix size")
    return out


def transform(a,axis,side):
    # Separate the integer products into 17-bit limbs so each dot product is safe.
    q=np.ascontiguousarray(np.moveaxis(a,axis,0))
    rows=q.shape[0]
    mat=half(rows,side)
    x=q.reshape(rows,-1)
    hi=x>>34
    mid=(x>>17)&(BASE-1)
    low=x&(BASE-1)
    demand(int(np.max(abs(hi)))<BASE and rows*BASE*(2<<BITS)<1<<63,"limbs")
    w=((mat@hi)>>1)+((mat@mid)>>18)+((mat@low)>>35)
    # Sum over all outputs the worst transform rounding and three floor errors.
    err=(l1(q)*rows+(1<<BITS)-1)>>BITS
    err+=3*q.size
    return np.moveaxis(w.reshape(q.shape),0,axis),err


class Box:
    """Polynomial with pointwise absolute radius, in units 1/S. Axes d,x,T."""
    def __init__(self,c,err=0):
        demand(c.dtype==np.int64 and c.size<500000 and np.max(abs(c))<8*S,"coefficient scale")
        # sum in int64 only after a non-cancelling bound
        demand(float(abs(c).sum(dtype=float))<32*S,"total size")
        self.c=c
        self.err=err
        self.thin()
        middle=int(self.c.flat[0])
        self.rad=l1(self.c)-abs(middle)+self.err
        self.lo=middle-self.rad
        self.hi=middle+self.rad

    @classmethod
    def rounded(cls,c):
        return cls(np.rint(c*S).astype(np.int64))

    def thin(self):
        for j in range(self.c.ndim):
            c=np.moveaxis(self.c,j,0)
            row=abs(c).reshape(len(c),-1).sum(axis=1)
            v=np.cumsum(row[::-1])
            count=min(len(row)-1,int(np.searchsorted(v,int(CUT*S),side="right")))
            if count:
                self.err+=int(v[count-1])
                self.c=np.moveaxis(c[:-count],0,j)

    def part(self,j,side):
        if self.c.shape[j]==1:
            return self
        c,e=transform(self.c,j,side)
        return Box(c,self.err+e)

    def variation(self):
        q=abs(self.c)
        return tuple(int(np.moveaxis(q,i,0)[1:].sum()) for i in range(self.c.ndim))


def prove(polys,accept,limit=58):
    """All polynomials share coordinates. Preserve the complete partition as a prefix tree."""
    leaves=[]
    bounds=[]
    deepest=0
    def visit(a,k,x):
        nonlocal deepest
        v=accept(a)
        if v is not None:
            reason,slack=v
            demand(slack>0,"strict inequality")
            deepest=max(k,deepest)
            leaves.append(str(reason))
            bounds.append(int(slack))
            return
        demand(k<limit,"stuck "+str((x,[(p.lo/S,p.hi/S,p.err/S) for p in a])))
        weights=np.array([p.variation() for p in a],float)
        w=weights/np.maximum(1,weights.sum(axis=1,keepdims=True))
        axis=int(w.sum(axis=0).argmax())
        leaves.append("dxt"[axis])
        for side in (-1,1):
            visit([p.part(axis,side) for p in a],k+1,x+"dxt"[axis]+str(side))
    visit(polys,0,"")
    return dict(count=len(bounds),depth=deepest,tree="".join(leaves),min_slack=min(bounds))
