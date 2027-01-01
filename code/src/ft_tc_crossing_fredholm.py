"""Continuous-time transfer determinant from exact finite-ring power traces.

All decisions use integer/outward endpoints. In the beta jets, the normalizer
is fixed at its value at the centre, so the raw j-th jet is beta^j / j! times
the j-th derivative. This is important for absolute remainder estimates.
"""
from fractions import Fraction as Rat
from functools import lru_cache
import hashlib
import json
from math import factorial, comb
from pathlib import Path
import zlib

from ft_tc_enclosure import I, S, ONE, ZERO, scaled, fmt
from ft_tc_open_trace import demand, frac
from ft_tc_global_report import sha
from ft_tc_crossing_moments import BASE, PARAM


SOURCES = ("crossing_fredholm","crossing_moments","deep_trace","enclosure","open_trace",
           "scale_field","global_report")


def pt(v):
    return I(scaled(v))


def mid(v):
    return I((v.lo+v.hi)//2)


def pm(v):
    return I(-v.mag(),v.mag())


def upper(v):
    return I(v.hi)


def lower(v):
    return I(v.lo)


def power(x,n):
    demand(n>=0, "negative power")
    v = ONE
    while n:
        if n%2: v *= x
        n //= 2
        if n: x *= x
    return v


def exp(x):
    if x.mag()<=32*S:
        return x.exp()
    y = exp(x/2)
    return y*y


def series(co, x):
    s = ZERO
    for c in reversed(co):
        s = s*x+c
    return s


def diff(co):
    return [v*i for i,v in enumerate(co) if i]


def taylor_exp(u, order):
    """Exponential coefficients in x, no remainder here."""
    c = [ONE]
    for i in range(1, order+1):
        c.append(c[-1]*u/i)
    return c


def tail(z, k):
    """Upper bound for sum_{m>=k} z^m/m!."""
    demand(k>=0 and z.lo>=0, "exponential tail")
    lead = power(z,k)/factorial(k)
    if z.hi < (k+1)*S:
        return upper(lead/(1-z/(k+1)))
    return upper(exp(z))


def conv(a,b,order):
    """Power product, only terms through the requested order."""
    m = min(len(a)+len(b)-1,order+1)
    lo,hi = [0]*m,[0]*m
    for i,v in enumerate(a[:m]):
        if not (v.lo or v.hi): continue
        l,h = v.lo,v.hi
        for j,w in enumerate(b[:m-i]):
            if not (w.lo or w.hi): continue
            q,r = w.lo,w.hi
            if l>=0 and q>=0:
                lo[i+j] += l*q
                hi[i+j] += h*r
            else:
                ps = (l*q,l*r,h*q,h*r)
                lo[i+j] += min(ps)
                hi[i+j] += max(ps)
    return [I(x//S,-(-y//S)) for x,y in zip(lo,hi,strict=True)]


def zero(beta,d):
    """Constant-path Perron eigenvalue and second/first ratio."""
    a = exp(beta*d/2)
    b = 1/a
    f = exp(beta/5)
    r = ((a-b)*(a-b)+4*exp(-4*beta/5)).sqrt()
    return f*(a+b+r)/2,(a+b-r)/(a+b+r)


def inputs(folder, label, count):
    return [folder/f"{label}-{n}"/name for n in range(1,count+1)
            for name in ("record.json","powers.z")]


@lru_cache(maxsize=16)
def load(folder,label,n):
    path = folder/f"{label}-{n}"
    info = json.loads((path/"record.json").read_bytes())
    demand(info["passed"] and info["n"]==n and info["label"]==label and
           tuple(info["param"])==PARAM[label] and info["base"]==BASE,"trace identity")
    for k,h in info["hashes"].items():
        demand(sha(Path(__file__).with_name(Path(k).name))==h, "source drift")
    demand(sha(path/"powers.z")==info["packed"],"payload drift")
    buf = zlib.decompress((path/"powers.z").read_bytes())
    demand(hashlib.sha256(buf).hexdigest()==info["raw"],"trace digest")
    arr = json.loads(buf)
    _,pmax,jmax,kmax = PARAM[label]
    demand(len(arr)==pmax+1 and arr[0]==[[1<<n]],"trace degree")
    for p,row in enumerate(arr):
        demand(len(row)==min(p//2,kmax)+1 and
               all(len(r)==min(jmax,p-2*k)+1 for k,r in enumerate(row)),"field degrees")
    return arr


@lru_cache(maxsize=24)
def fixed_field(folder,label,n,delta):
    """Exact evaluation of the longitudinal polynomial at a rational centre."""
    d0,_,degree,_ = PARAM[label]
    q = Rat(5,2)*delta-d0
    weights = [q.numerator**i*q.denominator**(degree-i) for i in range(degree+1)]
    arr = [[sum(a*b for a,b in zip(line,weights)) for line in row]
           for row in load(folder,label,n)]
    return q.denominator**degree, arr


def weights(beta, depth, derivatives):
    z = beta/5
    dp = [1]
    for i in range(depth,0,-1):
        dp.append(dp[-1]*i*z.denominator)
    den = dp[-1]
    a = [v*z.numerator**p for p,v in enumerate(reversed(dp))]
    return den,[[v*comb(p,j) for p,v in enumerate(a)] for j in range(derivatives+1)]


def trace(folder,label,n,beta,delta,lam,jets,order,box=None):
    """Series coefficients of Tr exp(-beta H_n) through the specified x order."""
    d0,depth,jmax,kmax = PARAM[label]
    demand(0<=jets<=3 and 0<=order<=kmax,"jet order")
    wb,w = weights(beta,depth,jets)
    wd,v = fixed_field(folder,label,n,delta)
    den = wb*wd
    # Remainders on the concentric beta disk, by absolute row sums.
    b = frac(beta)
    norm = power(lam,n)
    out = []
    for j in range(jets+1):
        r = b if not j else 21*b/20
        a = upper(r*n*(1+d0)/5)
        u = upper(frac(abs(delta-Rat(2*d0,5)))*r*n/2)
        c = upper(r*n/2)
        factor = (1<<n)*(20**j)
        rz = exp(a)*tail(u,jmax+1)
        row = []
        for k in range(order+1):
            num = sum(w[j][i]*v[i][k] for i in range(2*k,depth+1))
            num *= 25**k*S
            m = den*4**k
            main = I(num//m,-(-num//m))
            err = factor*power(c,2*k)*(tail(a+u,depth+1-2*k)+rz)/factorial(2*k)
            if box is not None:
                demand(j==0, "interval extension for the value only")
                b0,b1,db,dd,d1 = box
                h = n*(pt(".2")+d1/2)
                box_factor = (1<<n)*power(b1*n/2,2*k)*exp(b1*h)/factorial(2*k)
                err += box_factor*(db*(h+2*k/b0)+dd*b1*n/2)
            row.append((main+pm(err))/norm)
        out.append(row)
    return out


def add(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]


def elementary(traces, rho, jets, order):
    """Newton identities applied to the spatial (not Hamiltonian) spectrum."""
    z = [ZERO]*(order+1)
    es = [[[ONE,*z[1:]],*[z for _ in range(jets)]]]
    for n in range(1,len(traces)+1):
        ej = []
        for j in range(jets+1):
            line = z
            for i in range(1,n+1):
                for l in range(j+1):
                    a = conv(es[n-i][j-l],traces[i-1][l],order)
                    if not i%2:
                        a = [-u for u in a]
                    line = add(line,a)
            vals = []
            for k,v in enumerate(line):
                q = v/n
                demand(q.hi>=0, f"nonnegative minors at {(n,j,k)}")
                if k<n-2:
                    demand(q.lo<=0,"rank at zero")
                    q = ZERO
                elif not j and not k:
                    exact = 1+rho if n==1 else rho
                    demand(not (q-exact).sign(),"constant-path compression")
                    q = exact
                vals.append(I(max(0,q.lo),q.hi))
            ej.append(vals)
        es.append(ej)
    return es


def elementary_tail(j,n,beta,k,x):
    """Hadamard bound for omitted x terms in the j-th beta jet of e_n."""
    if n==0: return ZERO
    inc = 20**j
    r = beta if not j else beta*21/20
    z = r*n/2
    ratio = z*z*x/((2*k+1)*(2*k+2))
    demand(ratio.hi<S, "use a smaller x radius")
    # p1(0) at inflated beta divided by lambda(beta) <= 2 exp[(r-beta)*.4]
    a = exp((r-beta)*n*2/5) if j else ONE
    return upper(inc*(1<<n)*a*power(z,2*k)/(factorial(n)*factorial(2*k))/(1-ratio))


class Fredholm:
    def __init__(self,folder,delta,t,label="weak",count=8,jets=1,order=None,domain=None):
        self.delta = Rat(delta)
        self.t = Rat(t)
        demand(self.t>0 and 0<=self.delta<=Rat(2,5) and 3<=count<=8,"domain")
        self.d,self.b = frac(self.delta),frac(1/self.t)
        box = None
        if domain is not None:
            t,d = domain
            b = 1/t
            demand(t.lo>0 and d.lo>=0 and d.hi<=scaled(".4") and
                   not (b-self.b).sign() and not (d-self.d).sign(),"parameter box")
            box = lower(b),upper(b),upper(pm(b-self.b)),upper(pm(d-self.d)),upper(d)
            self.b,self.d = b,d
        self.lam,self.rho = zero(self.b,self.d)
        self.count,self.jets = count,jets
        self.order = PARAM[label][3] if order is None else order
        z = [trace(folder,label,n,1/self.t,self.delta,self.lam,jets,self.order,box)
             for n in range(1,count+1)]
        self.e = elementary(z,self.rho,jets,self.order)
        self.z = z

    def field(self,n,j,xmax):
        return [*self.e[n][j],I(0,elementary_tail(j,n,self.b,self.order+1,xmax).hi)]

    def level(self, m, xmax, energy, n=None, depth=38):
        """Enclose exp(n beta m x) det(I-exp(beta (energy - m x)) P).

        Return polynomial lower and upper coefficients valid simultaneously
        at all x in [0,xmax], using the odd and even minor truncations.
        """
        if n is None: n = self.count
        demand(n%2==0 and 4<=n<=self.count and m.lo>0 and xmax.lo>0 and depth>=self.order,"even order")
        price = self.b*m
        tr = series(self.field(1,0,xmax),xmax)
        gain = exp(self.b*energy)
        demand((tr*gain).hi<(n+1)*S, "alternating remainder")
        terms = [ZERO]*(depth+self.order+3)
        for i in range(n+1):
            a = (n-i)*price
            e = taylor_exp(a,depth)
            demand((a*xmax).hi<(depth+2)*S,"exponential range")
            e.append(e[-1]*a/(depth+1)*I(S,(1/(1-a*xmax/(depth+2))).hi))
            field = [u*power(gain,i) for u in self.field(i,0,xmax)]
            v = conv(e,field,len(terms)-1)
            if i==n:
                # E_(n+1) <= E_n (p_1 - p_1(0))/(n-1). Deleting any
                # dynamic path lowers the positive Gram determinant cost.
                dyn = self.field(1,0,xmax)
                dyn[0] = ZERO
                omitted = conv(v,dyn,len(terms)-1)
                v = [I(a.lo-(gain*c/(n-1)).hi,a.hi) for a,c in zip(v,omitted,strict=True)]
            terms = add(terms,[-q for q in v] if i%2 else v)
        return terms

    def bracket(self,m,xmax,n=None,depth=38):
        terms = self.level(m,xmax,ZERO,n,depth)
        demand(terms[0].lo<=0<=terms[0].hi, "zero field")
        return terms[1:]
