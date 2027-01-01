"""Short static open-block trace jets bounding the omitted Matsubara modes."""
from functools import lru_cache
from math import factorial

from ft_tc_enclosure import I, S, ZERO, ONE
from ft_tc_open_trace import demand
from ft_tc_scale_field import point
from ft_tc_strong_size_kernel import hi


SCALE=20000
ORDER=200


@lru_cache(maxsize=12)
def powers(k,delta,H):
    """Integer powers of SCALE*(C-Hamiltonian) and two field derivatives."""
    n=2**k
    rows=[]
    c=8*k+4  # C=c/10; subtract the all-down energy first.
    for i in range(n):
        walls=(i^(i<<1)).bit_count()
        e=delta*i.bit_count()+4000*walls
        demand(10*e<=10000*c,"shifted diagonal")
        rows.append((c*2000-2*e,[i^(1<<j) for j in range(k)]))
    matrices=[[int(i==j)*(r==0) for i in range(n) for j in range(n)] for r in range(3)]
    traces=[]
    den=1
    for _ in range(ORDER+1):
        line=[]
        for m in matrices:
            v=sum(m[::n+1])*S
            line.append(I(v//den,-(-v//den)))
        traces.append(tuple(line))
        den*=SCALE
        nxt=[[0]*(n*n) for _ in range(3)]
        for j in range(n):
            for i,(diag,edges) in enumerate(rows):
                idx=i*n+j
                prev=0
                for a,m in enumerate(matrices):
                    tot=sum(m[u*n+j] for u in edges)
                    nxt[a][idx]=diag*m[idx]+H*tot+a*(SCALE//2)*prev
                    prev=tot
        matrices=nxt
    return tuple(traces)


def ring(k,d,H,b):
    """Open interval with exterior spins fixed down. H is a field, not h^2."""
    demand(k in (1,2,3,4) and 0<d.lo==d.hi<=2*S//5 and
           0<H.lo==H.hi<=9*S//100 and b.lo==b.hi and
           0<b.lo<=84*S//10 and not ((d.lo*10000)%S or (H.lo*10000)%S),
           "open-block parameters")
    c=ONE*(8*k+4)/10
    demand((b*(c+k*H/2)).hi<32*S and
           S*32*32**(ORDER+1)*(ORDER+1)**2<factorial(ORDER+1),
           "open-block Taylor guard")
    table=powers(k,d.lo*10000//S,H.lo*10000//S)
    total=list(table[-1])
    for r in range(ORDER,0,-1):
        total=[u+b*v/r for u,v in zip(table[r-1],total,strict=True)]
    return tuple((z+I(0,1))*(-b*c).exp() for z in total)


def mul(u,v):
    a,b,c=u
    r,s,t=v
    return a*r,a*s+b*r,a*t+2*b*s+c*r


def active(d,beta,H):
    """Upper bounds for activity and second derivative through length four."""
    H=I(-(-H.hi//(S//10000))*(S//10000))
    b=hi(beta)
    blocks=[(ONE,ZERO,ZERO)]
    W={-1:blocks[0],0:blocks[0]}
    for k in range(1,5):
        w=W[k]=ring(k,d,H,b)
        for j in range(k):
            prod=mul(blocks[j],W[k-j-1])
            w=tuple(u-v for u,v in zip(w,prod,strict=True))
        demand(all(u.lo>0 for u in w),"positive constrained open weights")
        blocks.append(w)
    return {k:tuple(hi(u*((b-beta)*(k*point("1.2"))).exp()) for u in blocks[k])
            for k in range(1,5)}
