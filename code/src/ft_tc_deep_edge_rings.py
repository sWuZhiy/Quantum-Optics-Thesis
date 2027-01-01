"""Exact x=h^2 and x^2 coefficients of short rings, stable at T down to zero.

Residues at repeated poles are evaluated over the rationals. Eliminate the
second spatial eigenvalue with N=3,4 before taking the low-temperature limit.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod

from ft_tc_enclosure import I, ONE, ZERO, Jet
from ft_tc_open_trace import demand
from ft_tc_upper_bounds import enclose as _enclose

EDGE = F(".4")
LOW_T = F(".06")
enclose = lru_cache(512)(_enclose)


@lru_cache(None)
def residues(n,d):
    """Exact records (energy,count,[x]/beta,[x^2]/beta,[x^2]/beta^2).

    At each closed walk of length k use cyclicity: prefactor beta/(2^k k)
    times a simplex kernel with k energy nodes (not k+1).
    """
    demand(n in (3,4) and EDGE<=d<=F(".40005"),"ring domain")
    states = range(1<<n)
    energies = [d*x.bit_count()+EDGE*(x^(((x<<1)&((1<<n)-1))|(x>>(n-1)))).bit_count()
                for x in states]
    rows = {e:[e,F(m),F(0),F(0),F(0)] for e,m in Counter(energies).items()}
    for k in (2,4):
        for start,word in product(states,product(range(n),repeat=k)):
            state = start
            path = []
            for site in word:
                path.append(energies[state])
                state ^= 1<<site
            if state!=start:
                continue
            for e,m in Counter(path).items():
                inverses = [1/(y-e) for y in path if y!=e]
                value = prod(inverses)/(k*(1<<k))
                demand(m==1 or (m==2 and k==4),"unexpected pole")
                if m==1:
                    rows[e][2 if k==2 else 3] += value
                else:
                    rows[e][3] -= value*sum(inverses)
                    rows[e][4] += value
    ordered = tuple(tuple(rows[key]) for key in sorted(rows))
    A = 2*EDGE+d
    ground = ordered[0]
    demand(ground[:2]==(0,1) and ordered[1][0]==A,"excitation energy")
    demand(ground[2]==n/(4*A) and ground[3]==-n*zero_quartic(d) and
           ground[4]==ground[2]**2/2,"zero-temperature calibration")
    return ordered


def zero_quartic(d):
    """a4(T=0,Delta=d)."""
    return (d-EDGE)/(16*(2*EDGE+d)**3*(d+EDGE))


def leading(d):
    """F=F0+(c0+c1*beta)*exp(-beta*A)+subleading exponentials."""
    ground,first = residues(4,d)[:2]
    _,_,s0,t0,w0 = ground
    _,n,s,t,w = first
    demand(n==4,"four first excitations")
    return (n*t0-t)/4,(s0*(s-n*s0)+n*w0-w)/4


def scaled_correction(d,beta=None):
    """Enclose (F-F0)/(beta*z) and z=exp(-beta*A).

    If beta is absent, cover every beta>=1/LOW_T with interval bounds.
    For a finite beta Jet, also compute the first two beta derivatives.
    """
    A = 2*EDGE+d
    inv_b = I(0,enclose(LOW_T).hi) if beta is None else beta.inv()
    @lru_cache(None)
    def factor(e):
        demand(e>=0,"negative energy offset")
        if e==0:
            return ONE if beta is None else Jet(ONE)
        if beta is None:
            return I(0,(-enclose(e/LOW_T)).exp().hi)
        a = -beta*enclose(e)
        if a.v.lo>=-enclose(32).lo:
            return a.exp()
        a = (a/4).exp()
        return a*a*a*a
    z,q = factor(A),factor(d)
    def ring(n):
        ground,*rows = residues(n,d)
        _,_,s0,t0,w0 = map(enclose,ground)
        u = a = h = ZERO
        for e,m,s,_,w in rows:
            weight = factor(e-A)
            u += weight*enclose(m)
            a += weight*enclose(s)
            h += weight*enclose(w)
        # Singular residues of two close poles cancel. Bound their difference
        # by (1-exp(-beta*gap))/beta <= gap, even at infinite beta.
        j = 0
        while j<len(rows):
            e,t = rows[j][0],rows[j][3]
            j += 1
            if j<len(rows) and rows[j][0]-e<F(".1"):
                gap = rows[j][0]-e
                difference = (I(0,enclose(gap).hi) if beta is None else
                              (1-factor(gap))*inv_b)
                h += factor(e-A)*enclose(t)*difference
                e,t = rows[j][0],t+rows[j][3]
                j += 1
            h += factor(e-A)*enclose(t)*inv_b
        Z = 1+z*u
        shift = (a-u*s0)/Z
        phi = ((2*s0+z*shift)*shift/2-(h-u*(w0+inv_b*t0))/Z)/n
        return shift/n,phi
    a3,f3 = ring(3)
    a4,f4 = ring(4)
    lam = (1+q+((1-q)*(1-q)+4*z).sqrt())/2
    r = (q-z)/(lam*lam)
    z_over_rr = factor(2*EDGE-d)*lam*lam*lam*lam/((1-factor(2*EDGE))*(1-factor(2*EDGE)))
    r3 = r*r*r
    r4 = r3*r
    u,v = 1+r3,1+r4
    B = u*v*((3-r4)*u-(2-r3)*v)/(2*(1-r)*(1-r)*(1-r))
    return f4+r*u*(f4-f3)/(1-r)+B*z_over_rr*(a4-a3)*(a4-a3),z


def quartic(beta,d):
    b = Jet(beta,ONE)
    scale,z = scaled_correction(d,b)
    return b*z*scale+enclose(zero_quartic(d))
