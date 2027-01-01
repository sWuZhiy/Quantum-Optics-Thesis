"""Near-zero-T trace moments with internal 180-place outward rounding.

The large scale is needed only while disentangling the two nonzero zero-field roots.
The final 64-node interpolant is rounded back to the standard 60-place scale.
"""
import argparse
from math import factorial, isqrt
from pathlib import Path

from ft_tc_deep_trace import graph, advance
from ft_tc_enclosure import I, S
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, dot, weights, roots, provenance
from ft_tc_strong_moments import CODE

LABELS = ("0.4","0.40015","0.4003")
K,DEPTH,N = 5,730,64
CENTER,WIDTH = point("25.5"),point("9")
DEN = 40000
MODULES = (*CODE,"crossing_strip_frost_grid")
B = 10**180


class Big:
    """Integer endpoints in units 1/B. Every arithmetic primitive encloses."""
    __slots__ = ("lo","hi")

    def __init__(self,lo,hi=None):
        self.lo,self.hi = lo,hi if hi is not None else lo
        demand(type(lo) is type(self.hi) is int and lo<=self.hi,"big interval")

    def __add__(self,v):
        return Big(self.lo+v.lo,self.hi+v.hi) if isinstance(v,Big) else Big(self.lo+v*B,self.hi+v*B)

    __radd__ = __add__

    def __neg__(self):
        return Big(-self.hi,-self.lo)

    def __sub__(self,v):
        return self+(-v)

    def __rsub__(self,v):
        return -self+v

    def __mul__(self,v):
        if type(v) is int:
            return Big(*sorted((self.lo*v,self.hi*v)))
        q = (self.lo*v.lo,self.hi*v.lo,self.lo*v.hi,self.hi*v.hi)
        return Big(min(q)//B,-(-max(q)//B))

    __rmul__ = __mul__

    def __truediv__(self,v):
        if type(v) is int and v>0:
            return Big(self.lo//v,-(-self.hi//v))
        demand(v.lo>0,"nonpositive divisor")
        return self*Big(B*B//v.hi,-(-B*B//v.lo))

    def sqrt(self):
        l = isqrt(self.lo*B)
        r = isqrt(self.hi*B)
        return Big(l,r+int(r*r<self.hi*B))

    def exp(self):
        demand(max(abs(self.lo),abs(self.hi))<=32*B and
               2*B<2**111*factorial(111),"exponential budget")
        y = ONE
        for k in range(110,0,-1):
            y = 1+self*y/(64*k)
        return power(y+Big(-1,1),64)

    def sign(self):
        return int(self.lo>0)-int(self.hi<0)

    def standard(self):
        return I(self.lo*S//B,-(-self.hi*S//B))


ZERO,ONE = Big(0),Big(B)


def power(x,n):
    z = ONE
    for _ in range(n):
        z *= x
    return z


def wide_roots(n):
    if n==1:
        return [ZERO]
    demand(n>1 and n%2==0,"half angle")
    l = [((1+c)/2).sqrt() for c in wide_roots(n//2)]
    return l+[-v for v in reversed(l)]


def known(poly,n):
    k = len(poly)
    y = [ONE]+[ZERO]*k
    for _ in range(n):
        y = [sum((poly[j]*y[i-j] for j in range(min(i+1,k))),ZERO) for i in range(k+1)]
    return y[k]


def table(n,label):
    """Closed-path powers for n=6,7. Use h=1/32 and beta<=34.5."""
    z, rem = divmod(point(label).lo*DEN,2*S)
    demand(not rem and 6<=n<=7 and label in LABELS and DEN==40000, "node")
    rows,diagonal = graph(n,K,z)
    demand(35*(max(abs(row[0]) for row in rows)+625*n)<=DEN*110,"row norm")
    v = [0]*(len(rows)+1)
    for i,_ in diagonal:
        v[i] = 1
    scale, result = 1,[]
    for j in range(DEPTH+1):
        if j:
            v = advance(v,rows)
            scale *= DEN
        row = []
        for i in range(K+1):
            u = B*sum(v[a+i]*w for a,w in diagonal)
            row.append(Big(u//scale,-(-u//scale)))
        result.append(row)
    demand(result[0][0].lo==B*2**n and result[2][1].lo==B*n*2**(n-2),"power sum")
    return result



def spectrum(beta,d,tables,order):
    demand(16*B<=beta.lo<=beta.hi<=35*B,"beta")
    a,b = [(beta*(ONE/5+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<B,"isolated root")
    y = []
    for n in (order+1,order+2):
        table = tables[n]
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        values = [(u+Big(-1,1))/norm for u in line]
        demand(not (values[0]-1-power(rho,n)).sign(),"classical partition")
        y.append(values)
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,order+1):
        l,u = [(v[k]-known(p,n)-known(q,n))/n
               for n,v in zip((order+1,order+2),y,strict=True)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(power(rho,order)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [(-v/beta).standard() for v in log[1:]]




def run():
    data = provenance(MODULES)
    demand(K==5 and DEPTH==730 and N==64 and 2**58*110**731*B<factorial(731),"tail")
    z = wide_roots(N)
    basis = list(zip(*(weights(v)[:N] for v in roots(N))))
    rows = []
    for label in LABELS:
        tables = {n:table(n,label) for n in (K+1,K+2)}
        d = Big(point(label).lo*(B//S))
        samples = [spectrum(51*ONE/2+9*t,d,tables,K) for t in z]
        demand(all(abs(v.lo)<S and v.hi-v.lo<10**8 for row in samples for v in row),
               "moment widths")
        curves = [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
                   for i,a in enumerate(basis)] for b in zip(*samples)]
        rows.append(dict(delta=label,curves=curves))
        print(label,flush=True)
    demand(provenance(MODULES)["hashes"]==data["hashes"],"source drift")
    return dict(**data,N=N,order=K,degree=DEPTH,internal=B,center=CENTER.pair(),width=WIDTH.pair(),
                passed=True,rows=rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    write(args.output,run())
