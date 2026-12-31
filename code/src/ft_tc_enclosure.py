"""Outward fixed-point arithmetic for the infinite-chain quartic coefficient.

The only non-rational operations are sqrt (integer square root) and exp
(range reduction and a positive series with an explicit remainder).
No binary floating point enters any enclosure or sign decision.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, isqrt


S = 10**60


def scaled(s):
    if isinstance(s, float):
        raise TypeError("supply a decimal string")
    q = Fraction(s)*S
    if q.denominator != 1:
        raise ValueError("not representable at working scale")
    return q.numerator


def fmt(x):
    a, b = divmod(abs(x), S)
    return ("-" if x < 0 else "") + f"{a}.{b:060d}".rstrip("0").rstrip(".")


class I:
    """Closed interval. Constructor arguments are integers in units of 1/S."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        if type(lo) is not int or type(self.hi) is not int or lo > self.hi:
            raise ValueError("invalid interval")

    def pair(self):
        return [fmt(self.lo), fmt(self.hi)]

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if isinstance(other, int):
            return I(self.lo + other*S, self.hi + other*S)
        if not isinstance(other, I):
            return NotImplemented
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.lo*other, self.hi*other
            return I(min(a, b), max(a, b))
        if not isinstance(other, I):
            return NotImplemented
        a, b, c, d = self.lo, self.hi, other.lo, other.hi
        p = (a*c, a*d, b*c, b*d)
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def inv(self):
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("interval contains zero")
        return I(S**2//self.hi, -(-S**2//self.lo))

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I(self.lo//other, -(-self.hi//other))
        if isinstance(other, I):
            return self*other.inv()
        return NotImplemented

    def __rtruediv__(self, other):
        return self.inv()*other

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("sqrt below zero")
        u = isqrt(self.hi*S)
        return I(isqrt(self.lo*S), u + int(u*u < self.hi*S))

    def exp(self):
        return I(_exp(self.lo).lo, _exp(self.hi).hi)

    def sign(self):
        return int(self.lo > 0) - int(self.hi < 0)

    def mag(self):
        return max(abs(self.lo), abs(self.hi))


@lru_cache(maxsize=8192)
def _exp(x):
    if x < 0:
        return _exp(-x).inv()
    if x > 32*S:
        raise ValueError("exp outside verified reduction range")
    if x == 0:
        return I(S)
    # z=x/64 <= 1/2. After degree 44 the tail is at most
    # 2*(1/2)^45/45! < 1/S. Horner evaluation rounds outwards.
    if not 2*S < (1 << 45)*factorial(45):
        raise ArithmeticError("increase series order")
    a = b = S
    for k in range(44, 0, -1):
        den = 64*S*k
        a = S + x*a//den
        b = S - (-x*b//den)
    v = I(a, b+1)
    for _ in range(6):
        v = v*v
    return v


ZERO = I(0)
ONE = I(S)


class Jet:
    """Enclose a function and its first two actual derivatives on a box."""
    __slots__ = ("v", "d", "dd")

    def __init__(self, v, d=ZERO, dd=ZERO):
        self.v, self.d, self.dd = v, d, dd

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.dd)

    def __add__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v+o, self.d, self.dd)
        return Jet(self.v+o.v, self.d+o.d, self.dd+o.dd)

    __radd__ = __add__

    def __sub__(self, o):
        return self+(-o)

    def __rsub__(self, o):
        return -self+o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v*o, self.d*o, self.dd*o)
        return Jet(self.v*o.v, self.d*o.v+self.v*o.d,
                   self.dd*o.v+2*self.d*o.d+self.v*o.dd)

    __rmul__ = __mul__

    def inv(self):
        r = self.v.inv()
        return Jet(r, -self.d*r*r, (2*self.d*self.d*r-self.dd)*r*r)

    def __truediv__(self, o):
        if isinstance(o, Jet):
            return self*o.inv()
        return Jet(self.v/o, self.d/o, self.dd/o)

    def __rtruediv__(self, o):
        return self.inv()*o

    def sqrt(self):
        v = self.v.sqrt()
        d = self.d/(2*v)
        return Jet(v, d, (self.dd-2*d*d)/(2*v))

    def exp(self):
        v = self.v.exp()
        return Jet(v, v*self.d, v*(self.dd+self.d*self.d))


def kernel_factory(beta, delta, axis):
    """Confluent integrals on energy nodes (constant, Delta slope).

    Both coordinates are enclosed, derivatives hold the other one fixed.
    At the centre every energy is an exact scaled integer. Bound each
    enlarged simplex throughout the box by rescaling time and the integrand.
    """
    if beta.lo <= 0 or axis not in ("delta", "beta", "value"):
        raise ValueError("bad inverse temperature or axis")
    bc = (beta.lo+beta.hi)//2
    dc = (delta.lo+delta.hi)//2
    rb = (beta-I(bc)).mag()
    rd = (delta-I(dc)).mag()
    ratio = beta/I(bc)
    powers = [ONE]
    for _ in range(6):
        powers.append(powers[-1]*ratio)
    memo = {}

    def central(xs):
        if xs in memo:
            return memo[xs]
        n = len(xs)-1
        if xs[0] == xs[-1]:
            val = (-I(bc)*I(xs[0])).exp()
            for i in range(1, n+1):
                val = val*I(bc)/i
        else:
            val = (central(xs[:-1])-central(xs[1:]))/I(xs[-1]-xs[0])
        if val.lo <= 0:
            raise ArithmeticError("insufficient precision in divided difference")
        memo[xs] = val
        return val

    cache = {}

    def kernel(*nodes):
        key = tuple(sorted(nodes))
        if key in cache:
            return cache[key]
        xs = tuple(sorted(c+d*dc for c, d in key))
        n = len(xs)-1
        rad = max(rb*abs(c+d*dc) + beta.hi*rd*abs(d) for c, d in key)
        radius = -(-rad//S)
        variation = I(-radius, radius).exp()
        v = central(xs)*powers[n]*variation
        if axis == "value":
            cache[key] = v
            return v
        w = [(c+d*dc, d if axis == "delta" else I(c)+d*delta)
             for c, d in key if c or d]
        first, second = ZERO, ZERO
        for i, (x, dx) in enumerate(w):
            first += central(tuple(sorted(xs+(x,))))*dx*powers[n+1]*variation
            for y, dy in w[i:]:
                second += central(tuple(sorted(xs+(x,y))))*dx*dy*powers[n+2]*variation
        if axis == "delta":
            result = Jet(v, -first, 2*second)
        else:
            result = Jet(v, (n*v-first)/beta,
                         (n*(n-1)*v-2*n*first+2*second)/(beta*beta))
        cache[key] = result
        return result
    return kernel


def quartic_box(temp, delta, axis="delta"):
    """Enclose a4, partial and second partial wrt Delta or beta for J=-1/5."""
    if temp.lo <= 0 or axis not in ("delta", "beta"):
        raise ValueError("bad temperature or axis")
    b = Jet(temp.inv(), ONE if axis == "beta" else ZERO)
    d = Jet(delta, ONE if axis == "delta" else ZERO)
    j = -S//5
    u, v = ((-b*(I(j)+s*d/2)).exp() for s in (-1, 1))
    w = (b*I(j)).exp()
    disc = ((u-v)*(u-v) + 4*w*w).sqrt()
    lam = (u+v+disc)/2
    # (lam-u)(lam-v) = w^2. Avoid interval subtraction of two
    # nearly equal numbers in low-temperature minority weights.
    if delta.lo >= 0:
        p01, p10 = w*w/(lam*(lam-v)), 1-v/lam
    else:
        p01, p10 = 1-u/lam, w*w/(lam*(lam-u))
    pi = [p10*lam/disc, p01*lam/disc]
    p = [[u/lam, p01], [p10, v/lam]]
    K = kernel_factory(b.v, delta, axis)
    spin = (-1, 1)
    gap = {}
    z = (0, 0)
    m = [0, 0]
    one = pair = 0
    for l, s, t in product(range(2), repeat=3):
        a = (-2*j*spin[s]*(spin[l]+spin[t]), -spin[s])
        gap[l,s,t] = a
        pr = p[l][s]*p[s][t]
        m[l] += pr*K(z,a,z)
        one += pi[l]*pr*K(z,a,z,a,z)
    for l, s, t, r in product(range(2), repeat=4):
        a, c = gap[l,s,t], gap[s,t,r]
        both = (a[0]+c[0]+4*j*spin[s]*spin[t], a[1]+c[1])
        terms = (2*K(z,a,z,c,z)+2*K(z,a,both,c,z)
                 + K(z,a,both,a,z)+K(z,c,both,c,z))
        pair += pi[l]*p[l][s]*p[s][t]*p[t][r]*terms
    mu = pi[0]*m[0] + pi[1]*m[1]
    tail = pi[0]*pi[1]*(m[1]-m[0])*(m[1]-m[0])*lam/disc
    return (3*mu*mu/2-one-pair-tail)/(16*b)
