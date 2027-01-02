"""Certified oscillator enhancement from two spectral moments of a finite spin ring."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, lcm
from pathlib import Path

from ft_tc_descent_vote_field import (RUN, CODE, H, I, S, ZERO, ONE, box, pt, fmt, exp,
                                      power, demand, write, provenance, verified)

def arctan_inverse(m):
    """Alternating expansion of arctan(1/m), enclosing the first omitted term."""
    v = sum(F((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(48))
    return I(v*S//1,-(-(v+F(1,97*m**97))*S//1))


PI = 16*arctan_inverse(5)-4*arctan_inverse(239)
KERNEL = RUN/"vote/kernel.json"
BANDS = 32
L = 5
MODES = (*CODE,"descent_vote_modes")


def comm(a,b):
    """Real Pauli words Z^z X^x. ZX=iY, so [H,V] is real skew-symmetric."""
    w = defaultdict(F)
    for (z,x),r in a.items():
        for (u,v),s in b.items():
            p = (x&u).bit_count()%2-(z&v).bit_count()%2
            if p:
                w[z^u,x^v] -= 2*p*r*s
    return {k:u for k,u in w.items() if u}


def basic(m,h):
    op = {(0,1<<i):h/2 for i in range(m)}
    op.update({(1<<i,0):F(19,100) for i in range(m)})
    op.update({(3<<i,0):F(-1,5) for i in range(m-1)})
    return op


def observables(h):
    """Local densities of H, [V,[H,V]] and -[[H,V],[H,[H,V]]]."""
    ham = basic(7,h)
    v = {(0,1<<i):F(1,2) for i in range(7)}
    site = {(0,8):F(1,2)}
    u,t = comm(ham,v),comm(ham,site)
    local = {(0,8):h/2,(8,0):F(19,100),(24,0):F(-1,5)}
    return local,comm(v,t),{k:-p for k,p in comm(u,comm(ham,t)).items()}


def cluster(poly):
    """Average each translated monomial over the available block positions."""
    w = defaultdict(F)
    for (z,x),a in poly.items():
        support = z|x
        k = (support&-support).bit_length()-1
        demand(k>=0,"identity not expected")
        z,x = z>>k,x>>k
        m = L+1-(z|x).bit_length()
        demand(m>=1,"cluster support")
        for j in range(m):
            w[z<<j,x<<j] += a/m
    return {k:v for k,v in w.items() if v}


def sparse(poly,n):
    den = lcm(*(q.denominator for q in poly.values()))
    rows = [{} for _ in range(1<<n)]
    for (z,x),a in poly.items():
        demand(not ((z&x).bit_count()%2),"symmetric words")
        val = int(den*a)
        for i,row in enumerate(rows):
            row[i^x] = row.get(i^x,0)+(-1)**((i&z).bit_count()%2)*val
    return den,rows


def positive(poly,shift):
    """Sylvester criterion via integral Bareiss pivots with no permutations."""
    den,rows = sparse({**poly,(0,0):shift},L)
    n = len(rows)
    a = [[r.get(j,0) for j in range(n)] for r in rows]
    d = 1
    for k in range(n):
        p = a[k][k]
        demand(p>0 and den>0,"nonpositive minor")
        for i in range(k+1,n):
            r = a[i]
            for j in range(i,n):
                q = p*r[j]-r[k]*a[k][j]
                r[j],rem = divmod(q,d)
                demand(not rem,"Bareiss division")
                a[j][i] = r[j]
        d = p


@lru_cache(maxsize=BANDS+1)
def ring_powers(h):
    """Powers of (1.56-H_4(-h)), a nonnegative matrix entrywise."""
    p = basic(4,-h)
    p[(9,0)] = F(-1,5)
    p = {k:-v for k,v in p.items()}
    p[(0,0)] = F("1.56")
    den,rows = sparse(p,4)
    demand(min(min(r.values()) for r in rows)>=0 and
           max(sum(r.values()) for r in rows)<=4*den,"thermal norm")
    n = len(rows)
    a = [[int(i==j) for j in range(n)] for i in range(n)]
    out = [n]
    for _ in range(132):
        nxt = []
        for row in rows:
            b = [0]*n
            for j,val in row.items():
                if val:
                    for k,u in enumerate(a[j]):
                        b[k] += val*u
            nxt.append(b)
        a = nxt
        out.append(sum(row[i] for i,row in enumerate(a)))
    return den,out


def energy(t,h,slope):
    """Secant bound using a trial product state and the four-site spin trace."""
    b = 1/t
    r = 4*b/5
    den,terms = ring_powers(h)
    q = r/den
    total = ZERO
    for k in range(len(terms)-1,-1,-1):
        total = terms[k]+q*total/(k+1)
    k = len(terms)
    ratio = 4*r/(k+1)
    demand(ratio.hi<S,"trace tail")
    total += 16*power(4*r,k)/factorial(k)/(1-ratio)
    z = 1/(1+slope*slope).sqrt()
    e = -z*z/5-pt(".19")*z-pt(str(h))*z*slope/2
    # ln(u) <= u-1, u = exp(4*r*e) Z_4(r).
    return e+(exp(r*(4*e-pt("1.56")))*total-1)/(4*(b-r))


@lru_cache(maxsize=BANDS+1)
def matrices(h):
    return tuple(map(cluster,observables(h)))


def certified(t):
    lam,start = {".125":(10,".565"),".15":(8,".55"),".195":(5,".495")}[t]
    step = H.lo//BANDS
    demand(step*BANDS==H.hi,"field bands")
    result = []
    for j in range(BANDS):
        a,b = I(j*step),I((j+1)*step)
        slope = (a+b)/pt("2.36")
        # Candidates are checked at both endpoints with a common product state.
        lo = pt(start)-pt(".55")*b*b
        hi = pt(".845")+pt(".45")*b*b
        ends = []
        for field in (a,b):
            h = F(field.lo,S)
            ham,m,q = matrices(h)
            top = energy(pt(t),h,slope)
            pos = defaultdict(F,m)
            for k,v in ham.items():
                pos[k] += lam*v
            positive(pos,-F((lo+lam*top).hi,S))
            positive({k:-v for k,v in q.items()},F(hi.lo,S))
            ends.append(fmt(top.hi))
        result.append(dict(energy=ends,m1=fmt(lo.lo),m3=fmt(hi.hi)))
    return dict(T=t,bands=result,lambda_energy=lam)


def enhancement(t,g,m1,m3,order=48):
    """A lower bound on the conditional exponent and on half the drift variance."""
    demand(t.lo>0 and g.lo>0 and m1.lo>0 and m3.lo>0 and order>=1,"moments")
    r = exp(-1/t)
    variance = (1+r)/(2*(1-r))-t
    a,b = ZERO,ZERO
    for j in range(1,order+1):
        nu = 2*PI*t*j
        d = m1*m1/(m3+m1*nu*nu)
        freq = 1/(1+nu*nu)
        fraction = t*freq/variance
        demand(0<fraction.lo<=fraction.hi<S,"projected mode")
        a += d*freq*(1-fraction)
        b += d*freq*fraction
    return exp(8*g*g*a),8*g*g*b


def run(path=KERNEL):
    info = provenance(MODES,[path])
    data = verified(path)
    demand(data["passed"] and all(r["cap"]==fmt(H.lo) for r in data["records"]),
           "kernel data")
    rows = [certified(r["ref"]["T"]) for r in data["records"]]
    demand(info==provenance(MODES,[path]),"input drift")
    return dict(**info,passed=True,threads=1,blocks=L,cap=fmt(H.lo),rows=rows,
                scope="Finite static spin moments for all N>=7 and all |h|<=cap.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    path = p.parse_args().output
    demand(not path.exists(),"output exists")
    write(path,run())
