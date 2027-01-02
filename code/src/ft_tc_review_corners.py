"""Independent determinant bound at 16 logarithmic corners per turn panel."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import factorial as fac, isqrt
from pathlib import Path
import zlib

from ft_tc_review_minors import (A, K, PACK, PREV, ROOT, decode, provenance,
                                 require, save)

GUARD = PREV / "locus/guard.json"
SIGN = PREV / "locus/sign.json"
W = 10**28
D = 27
R = F(107, 100)
U = F(234, 1000)
MAXTRACE = F(17, 10)


def floor(x):
    return x.numerator//x.denominator


def ceil(x):
    return -floor(-x)


def divup(a, b):
    return -(-a//b)


def upper_tail(x, first):
    require(0 <= x < first+1, "exponential tail")
    return x**first / fac(first) / (1-x/(first+1))


def expo(x):
    """Integers enclosing W*exp(x), x nonnegative."""
    require(0 <= x <= 12, "exp range")
    a, b = x.numerator, x.denominator
    lo = hi = W
    for j in range(72, 0, -1):
        lo = W + lo*a//(b*j)
        hi = W + divup(hi*a, b*j)
    return lo, hi + ceil(W*upper_tail(x, 73))


def expr(x):
    a, b = expo(x)
    return F(a,W), F(b,W)


def sq(x):
    a = isqrt(floor(x*W*W))
    return F(a,W), F(a+1,W)


def tanhc(x):
    require(x > 0, "positive argument")
    a,b = expr(2*x)
    return (a-1)/(a+1)/x, (b-1)/(b+1)/x


def state(t,z):
    """Point enclosure of lambda, pi+, Pr(+,- at distance 2), and 1+rho."""
    v = t*z/2
    a,b = expr(v)
    s,S = (a-1/a)/2, (b-1/b)/2
    c,C = (a+1/a)/2, (b+1/b)/2
    m,M = expr(t)
    p,P = 1/M, 1/m
    d,dd = sq(s*s+p)[0], sq(S*S+P)[1]
    l,L = expr(t/4)
    return ((l*(c+d),L*(C+dd)), ((1+s/dd)/2,(1+S/d)/2),
            (p*c/dd/(C+dd)**2, P*C/d/(c+d)**2), 2*C/(C+d))


def axes(t,z):
    """One box for t,z,lambda and u using the two-neighbour conditional."""
    a,b = t
    c,d = z
    require(0 < a <= b <= 4 and 0 < c <= d <= F(11,20)
            and b*(1+2*d)<=F(584,100), "raw series domain")
    left, right = state(a,c), state(b,d)
    lam = left[0][0], right[0][1]
    pi = left[1][0], right[1][1]
    mix = right[2][0], left[2][1]
    f = tanhc(b*(1+d)/2)[0], tanhc(a*(1+c)/2)[1]
    g = tanhc(b*(1-c)/2)[0], tanhc(a*(1-d)/2)[1]
    v = tanhc(b*d/2)[0], tanhc(a*c/2)[1]
    require(mix[1] < min(pi[0], 1-pi[1]), "pair weights")
    u = []
    for i,limit in enumerate((min,max)):
        u.append(limit(((q-h)*f[i]+(1-q-h)*g[i]+2*h*v[i])/2
                       for q,h in product(pi,mix)))
    # Hold v at its minimum while taking exp(-t) at its minimum.
    trace = state(b,a*c/b)[3]
    require(lam[0]>1 and u[0]>=U and trace<=MAXTRACE, "normalization")
    return tuple((F(floor(x*W),W),F(ceil(y*W),W)) for x,y in (t,z,lam,u)),trace


def cosh_power(n,k):
    c = [F(1)] + [F(0)]*k
    for _ in range(n):
        c = [sum(c[j]/fac(2*(i-j)) for j in range(i+1)) for i in range(k+1)]
    return c


def discarded():
    """Negative contributions with k>13 or total degree>27, divided by X^3."""
    y = R/U
    require(4*U*R > 1, "range")
    for lo,hi in ((F(0), F(3,5)), (F(3,5),R)):
        a,b = expr(sq(hi/U)[1])
        require(MAXTRACE*(b+1/a)/2 < 7*expr(lo)[0], "alternation")
    remainder = F(0)
    for n in (1,3,5):
        c = cosh_power(n,K+1)
        factor = MAXTRACE**n/fac(n)
        b = (5-n)*R
        ratio = n*n*y/((2*K+3)*(2*K+4))
        require(ratio<1, "even series")
        omitted = c[-1]*y**(K+1)/(1-ratio)*expr(b)[1]
        partial = sum(c[k]*y**k*upper_tail(b,D+1-k) for k in range(K+1))
        remainder += factor*(omitted+partial)
    return ceil(W*remainder/R**3)


def prepare(data):
    decode(data)
    require(len(data)==6, "five nontrivial orders")
    cells, extras = {}, {}
    for n,table in enumerate(data):
        rounding = ceil if n % 2 else floor
        for a,k,j,b in table:
            scaled = F(b*W*11**j,20**j*fac(n)*fac(a+2*k))
            cells.setdefault((n,k),[]).append((a,j,rounding(scaled)))
        if n % 2:
            for k in range(K+1):
                if k < n-2:
                    continue
                extras[n,k] = ceil(2**n*n**(2*k)*W*upper_tail(F(73,10),A+1)/fac(2*k))
                cells.setdefault((n,k),[])
    return cells, extras


def powers(point, up):
    r = ceil if up else floor
    return [r(W*point**i) for i in range(A+1)]


def raw(data,t,z,odd):
    cells, extras = data
    a,b = powers(t/4,odd),powers(z*20/11,odd)
    table = {}
    for (n,k), terms in cells.items():
        if n%2 != odd:
            continue
        val = dt = dz = 0
        if odd:
            val = sum(a[i]*b[j]*w for i,j,w in terms)
            val += extras[n,k]*W*W
        else:
            for i,j,w in terms:
                v = a[i]*b[j]*w
                val += v
                dt += i*v
                dz += j*v
        table[n,k] = val,dt,dz
    return table


def factors(lam,u,odd):
    rounding = ceil if odd else floor
    return ([rounding(W/lam**n) for n in range(6)],
            [rounding(W/u**k) for k in range(K+1)])


def weights(index):
    return {key: [(5-key[0])**(j-key[1])*(fac(D)//fac(j-key[1]))
                  for j in range(key[1],D+1)] for key in index}


def panel(data, coeff, row, tail):
    bounds,tr = axes(*(tuple(map(F,row[k])) for k in ("t","z")))
    tc,zc,lc,uc = [sum(x)/2 for x in bounds]
    pos = raw(data,tc,zc,False)
    l0,u0 = factors(lc,uc,False)
    result = [None]*(D+1)
    scale = W**6*fac(D)
    # All lower affine functions act on the logarithms of the variables.
    for t,z in product(*bounds[:2]):
        neg = raw(data,t,z,True)
        dt,dz = floor(W*(1-tc/t)),floor(W*(1-zc/z))
        for lam,u in product(*bounds[2:]):
            dl,du = floor(W*(1-lam/lc)),floor(W*(1-u/uc))
            l1,u1 = factors(lam,u,True)
            current = [0]*(D+1)
            for (n,k),(value,x,y) in pos.items():
                v = (value*(W+n*dl+k*du)+x*dt+y*dz)*l0[n]*u0[k]
                for j,q in enumerate(coeff[n,k], k):
                    current[j] += v*q
            for (n,k),(value,_,_) in neg.items():
                v = value*l1[n]*u1[k]*W
                for j,q in enumerate(coeff[n,k], k):
                    current[j] -= v*q
            for j in range(3,D+1):
                m = W*current[j]//scale
                result[j] = m if result[j] is None else min(m,result[j])
    lo = 0
    for q in reversed(result[3:]):
        lo = q + min(0, floor(lo*R))
    require(lo > tail, ("nonpositive margin",row["z"],lo,tail))
    return dict(t=row["t"],z=row["z"],lambda_lower=floor(bounds[2][0]*W),
                u_lower=floor(bounds[3][0]*W),trace_upper=ceil(tr*W),
                coefficients=result[3:],net=lo-tail)


def run(record):
    meta = json.loads(record.read_bytes())
    require(meta["passed"] and meta["hashes"][PACK.relative_to(ROOT).as_posix()]==
            provenance(PACK)["hashes"][PACK.relative_to(ROOT).as_posix()], "pack integrity")
    data = prepare(json.loads(zlib.decompress(PACK.read_bytes())))
    coeff = weights(data[0])
    tail = discarded()
    source = json.loads(GUARD.read_bytes())["segments"]
    tiles = [r for r in json.loads(SIGN.read_bytes())["segments"] if r["sign"]>=0]
    require(len(source)==len(tiles)==364 and
            all(s["t"]==t["t"] and s["z"]==t["z"] for s,t in zip(source,tiles))
            and source[0]["z"][0]=="0.056023" and source[-1]["z"][1]=="0.55"
            and all(a["z"][1]==b["z"][0] for a,b in zip(source,source[1:])), "coverage")
    values = []
    for i,s in enumerate(source):
        r = panel(data,coeff,s,tail)
        if i%70==0:
            print(i,r["net"]/W,flush=True)
        values.append(r)
    worst = min(range(len(values)),key=lambda i:values[i]["net"])
    print("worst",worst,values[worst]["net"]/W,flush=True)
    return dict(**provenance(Path(__file__).resolve(), PACK, GUARD, SIGN, record),
                passed=True, scale=W, total_degree=D, discarded=tail,
                X_cap=str(R), minimum_lower=values[worst]["net"], minimum_index=worst,
                panels=values, scope="Cubic-and-higher only. Assumes the turn tube "
                "and the sign of the quartic on its applicable subset.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    require(not args.output.exists(),"output exists")
    save(args.output, run(args.input.resolve()))
