"""Outward power-series enclosures of short-chain traces in x=h^2.

J=-1/5, Pauli spins. The open chain has fixed spins at both ends, each
carrying half of the longitudinal term. Periodic n=2 counts both bonds.
All trace decisions use integers. See finite-t-global-schur.md.
"""
from fractions import Fraction
from math import factorial, lcm
from ft_tc_enclosure import I, S, ONE, ZERO

# Each series stores n exact-order enclosures, then a remainder multiplying x^n.
# All remainders apply on 0 <= x <= 2.
XMAX = 2
NORM = 10**180
POWER = 220


def up(a,b):
    return -(-a//b)


def frac(q):
    return I(q.numerator*S//q.denominator,up(q.numerator*S,q.denominator))


def demand(condition, msg):
    if not condition:
        raise ArithmeticError(msg)


def characteristic(diagonal, flip, n):
    """Integer power sums for k<=2^n, then Newton identities for det(I-zQ)."""
    size = 1 << n
    powers = [[size]]
    for k in range(1,size+1):
        powers.append([0]*(k//2+1))
    for start in range(size):
        cur = {(start,0):1}
        for k in range(1,size+1):
            nex = {}
            for (state,degree),v in cur.items():
                key = (state,degree)
                nex[key] = nex.get(key,0)+v*diagonal[state]
                for bit in range(n):
                    key = (state^(1<<bit),degree+1)
                    nex[key] = nex.get(key,0)+v*flip
            for j in range(k//2+1):
                powers[k][j] += nex.get((start,2*j),0)
            cur = nex
    det = [[1]]
    for k in range(1,size+1):
        row = [0]*(k//2+1)
        for i in range(k):
            for j,p in enumerate(det[i]):
                for l,q in enumerate(powers[k-i]):
                    row[j+l] -= p*q
        demand(all(v%k==0 for v in row),"Newton division")
        det.append([v//k for v in row])
    return powers,det


def exp_moments(diag, flip, n, degree):
    """Coefficients of the trace to POWER in the exponential, with rounding.

    Q=(diag + h*flip*adjacency)/den; use integer powers for the first
    matrix dimension steps. Later iterate the Cayley-Hamilton recurrence
    on trace(Q^k)/k!. Signs need not be positive in this recurrence.
    """
    den = lcm(flip.denominator,*(v.denominator for v in diag))
    p,det = characteristic([int(v*den) for v in diag],int(flip*den),n)
    m = 1<<n
    last = []
    lo, hi = [0]*degree, [0]*degree
    denoms = [den**i for i in range(m+1)]
    # Precompute nonzero recurrence multipliers.
    weights = [[(j,-c) for j,c in enumerate(row) if c] for row in det]
    for k in range(POWER+1):
        size = min(degree,k//2+1)
        if k<=m:
            divisor = denoms[k]*factorial(k)
            aa = [v*NORM//divisor for v in p[k][:size]]
            bb = [up(v*NORM,divisor) for v in p[k][:size]]
        else:
            aa,bb = [0]*size,[0]*size
            divisor = 1
            for i in range(1,m+1):
                divisor *= den*(k-i+1)
                u,v = last[-i]
                for j,c in weights[i]:
                    if c>0:
                        small,big = u,v
                    else:
                        small,big = v,u
                    for l in range(min(len(small),size-j)):
                        aa[j+l] += c*small[l]//divisor
                        bb[j+l] -= (-c*big[l])//divisor
        for j in range(size):
            lo[j]+=aa[j]
            hi[j]+=bb[j]
        last.append((aa,bb))
        if len(last)>m:
            last.pop(0)
    zmax = max(map(abs,diag))+n*flip
    demand(zmax<=34 and POWER+2>=68,"exponential series bound exceeded")
    tail = up(m*2*34**(POWER+1)*S, factorial(POWER+1))
    return [I(a*S//NORM-tail,up(b*S,NORM)+tail) for a,b in zip(lo,hi)]


def short_trace(temp, delta, n, ends, degree):
    """Unnormalized partition function. ends=None for n=2 or 3 periodic."""
    demand(1<=n<=3 and (ends is not None or n>=2),"short-chain dimensions")
    demand(degree>=24 and temp.lo>0,"bad scale")
    fixed = ends is not None
    demand(not fixed or (len(ends)==2 and all(s in (-1,1) for s in ends)), "fixed endpoints")
    j = Fraction(-1,5)
    # Rational centres on the 10^-24 lattice; off-centre weights by comparison.
    unit = 10**24
    def midpoint(a):
        return Fraction((a.lo+a.hi)*unit//(2*S),unit)
    t0,d0 = midpoint(temp),midpoint(delta)
    energies = []
    for state in range(1<<n):
        spins = tuple(2*((state>>k)&1)-1 for k in range(n))
        seq = (ends[0],*spins,ends[1]) if fixed else (*spins,spins[0])
        bonds = sum(l*r for l,r in zip(seq,seq[1:]))
        energies.append(j*bonds+d0*(2*sum(spins)+(sum(ends) if fixed else 0))/4)
    vals = exp_moments([-e/t0 for e in energies],1/(2*t0),n,degree)
    beta = temp.inv()
    db = I((beta-frac(1/t0)).mag())
    dd = I((delta-frac(d0)).mag())
    shift = db*frac(max(map(abs,energies)))+beta*dd*(n+int(fixed))/2
    change = I(-shift.hi,shift.hi).exp()
    ratio = beta*frac(t0)
    result=[]
    for val in vals:
        demand(val.hi>=0,"negative trace coefficient")
        result.append(I(max(0,val.lo),val.hi)*change)
        change = change*ratio*ratio
    # Dyson coefficients: ||V|| <= n/2. Positive normalized-time integrals.
    span = n+int(fixed)
    prefactor = (beta*span*(frac(-j)+I(delta.mag())/2)).exp()*(1<<n)
    y=beta*n/2
    tail=prefactor
    for k in range(1,2*degree+1):
        tail=tail*y/k
    ratio=y*y*XMAX/((2*degree+1)*(2*degree+2))
    demand(ratio.hi<S,"field tail diverges")
    result.append(I(0,(tail/(1-ratio)).hi))
    return result
