"""Outward coefficients a2,...,a10 for J=-1/5, Delta=.40024.

The quantum ring traces are power sums of the spatial transfer operator.
At zero field two eigenvalues are nonzero and simple. The remaining
eigenvalues contribute O(x**n) to the nth power sum for x=h**2 >= 0:
by interlacing they are bounded by the nonconstant-path compression,
whose Hilbert-Schmidt norm is O(x). Thus lengths six and seven recover
the first five coefficients of the leading eigenvalue, without a finite
size extrapolation. This module bounds coefficients only, not the tail
of the field expansion.
"""
from functools import lru_cache
from math import factorial

from ft_tc_enclosure import I, S, ZERO, ONE, scaled
from ft_tc_independent_rings import orbits

ORDER = 5
DEGREE = 264
DEN = 25000
DELTA = I(scaled(".40024"))
BMIN, BMAX = scaled("7.63"), scaled("8.37")


def _check(valid, why):
    if not valid:
        raise ArithmeticError(why)


@lru_cache(maxsize=2)
def _powers(n):
    """Exact integer powers, then enclose [h^(2k)] Tr(-H_n)^p once.

    Flip the sign of the transverse field by a unitary. In DEN*(-H_n)
    the diagonal is 5000*sum(zz)-5003*sum(z), each flip is 12500*h.
    The dihedral orbit recursion stores only matrix elements that can
    still contribute to a closed path with at most ten flips.
    """
    _check(n in (6, 7) and 2*5003*S == DEN*DELTA.lo == DEN*DELTA.hi,
           "wrong ring settings")
    rows, diagonal, bonds = orbits(n, ORDER)
    data = [(5000*bonds[s]-5003*(2*s.bit_count()-n), *adj) for s,adj in rows]
    v = [0]*(len(rows)+1)
    for i,_ in diagonal:
        v[i] = 1
    table = []
    denominator = 1
    for p in range(DEGREE+1):
        if p:
            v = [a*v[i] + 12500*(v[b]+v[c]+v[d]+v[e]+v[f]+v[g]+v[j]+v[k])
                 for i,(a,b,c,d,e,f,g,j,k) in enumerate(data)]
            v.append(0)  # Sentinel at index -1 for absent neighbours.
            denominator *= DEN
        row = []
        for k in range(ORDER+1):
            num = S*sum(v[i+k]*count for i,count in diagonal)
            row.append(I(num//denominator, -(-num//denominator)))
        table.append(tuple(row))
    return tuple(table)


def _periodic(beta, n):
    """Horner evaluation with an entrywise absolute-series remainder."""
    # At |h|=1 the absolute row sum of beta*H is at most 53.
    # This also bounds each coefficient of the corresponding power.
    _check(n*beta.hi*(5000+5003+12500) <= 53*DEN*S, "power norm")
    _check(DEGREE+2 >= 2*53 and
           2*(1 << n)*53**(DEGREE+1)*S < factorial(DEGREE+1), "series tail")
    table = _powers(n)
    values = table[-1]
    for p in range(DEGREE, 0, -1):
        values = [a+beta*b/p for a,b in zip(table[p-1], values, strict=True)]
    return [a+I(-1,1) for a in values]


def _power(a, n):
    y = ONE
    for _ in range(n):
        y = y*a
    return y


def _known(poly, n):
    """Coefficient of x^k from terms with index < k, where k=len(poly)."""
    k = len(poly)
    y = [ONE]+[ZERO]*k
    for _ in range(n):
        y = [sum((poly[j]*y[i-j] for j in range(min(i+1,k))), ZERO)
             for i in range(k+1)]
    return y[k]


def coefficients(beta: I) -> list[I]:
    """Enclose [h^(2k)] (f_spin(T,h)-f_spin(T,0)), k=1,...,5.

    Supply a single inverse temperature or a narrow outward node.
    """
    _check(BMIN <= beta.lo <= beta.hi <= BMAX and beta.hi-beta.lo <= scaled("1e-55"),
           "inverse temperature outside node domain")
    d0,d1 = ((beta*(I(S//5)+s*DELTA/2)).exp() for s in (1,-1))
    gap = ((d0-d1)*(d0-d1)+4*(-2*beta/5).exp()).sqrt()
    lam = (d0+d1+gap)/2
    rho = (d0+d1-gap)/(2*lam)
    _check(0 < rho.lo <= rho.hi < S, "zero-field spectrum")
    # Divide by the constant lambda_+(0)^n before extracting coefficients.
    traces = {}
    for n in (6,7):
        norm = _power(lam,n)
        traces[n] = [z/norm for z in _periodic(beta,n)]
        _check((traces[n][0]-1-_power(rho,n)).sign()==0, "zero-field trace")
    plus,minus = [ONE],[rho]
    logs = [ZERO]
    for k in range(1,ORDER+1):
        # At each order r_n = plus[k] + rho^(n-1) minus[k].
        a,b = ((traces[n][k]-_known(plus,n)-_known(minus,n))/n for n in (6,7))
        plus.append((b-rho*a)/(1-rho))
        minus.append((a-b)/((1-rho)*_power(rho,5)))
        # Differentiate log(lambda_+(x)/lambda_+(0)) as a formal series.
        logs.append(plus[k]-sum((j*logs[j]*plus[k-j] for j in range(1,k)),ZERO)/k)
    return [-z/beta for z in logs[1:]]
