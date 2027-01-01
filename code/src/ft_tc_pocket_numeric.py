"""Rigorous small-field coexistence brackets via fixed-boundary open chains.

At J=-1/5, omega=1 and x=h^2, recover coefficients of R=(f(0)-f(h))/x
from exact integer traces. Cauchy derivative bounds control the omitted terms.
The caller must separately exclude all larger fields for a global assertion.
"""
import argparse
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import factorial, lcm
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_pair_trace import J, trace_disk
from ft_tc_sextic_box import sextic_box

ROOT = Path(__file__).resolve().parents[2]
TEMP = ".12559936"
DELTAS = (".4001", ".4002", ".40024", ".40025851")


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def power(x, n):
    need(n >= 0, "negative power")
    v = ONE
    for _ in range(n):
        v = v*x
    return v


def initial_powers(diag, sites, degree):
    """tr (diag + t sum X_i)^p through p=dim, in powers of t^2.

    Encode t as a power of 2. Nonnegative coefficients are bounded by
    dim*(max(diag)+sites)^dim by the row sum at t=1. Exact integer bit
    extraction thus recovers each coefficient, even after discarding
    terms of degree above 2*degree.
    """
    dim = 1 << sites
    need(len(diag) == dim and min(diag) >= 0, "invalid diagonal")
    width = (dim*(max(diag)+sites)**dim).bit_length()
    mask = (1 << (width*(2*degree+1)))-1
    low = (1 << width)-1
    rows = [[int(i==j) for j in range(dim)] for i in range(dim)]
    links = [[i^(1<<s) for s in range(sites)] for i in range(dim)]
    powers = [[dim]+[0]*degree]
    for p in range(1,dim+1):
        nxt = []
        for idx, near in enumerate(links):
            # Multiply on the left by the shifted sparse matrix.
            off = zip(*(rows[j] for j in near))
            nxt.append([(diag[idx]*v+(sum(col)<<width))&mask
                        for v,col in zip(rows[idx],off)])
        rows = nxt
        value = sum(rows[j][j] for j in range(dim))
        need(not any((value >> (width*k))&low for k in range(1,2*degree,2)),
             "odd trace term")
        powers.append([(value >> (width*2*k))&low for k in range(degree+1)])
    return powers


def extend_powers(powers, stop):
    """Newton identities, then Cayley-Hamilton in the truncated series ring."""
    dim = len(powers)-1
    size = len(powers[0])
    c = [[1]+[0]*(size-1)]
    for p in range(1,stop+1):
        result = [0]*size
        # e_0 p_n + ... + e_(n-1) p_1 = -n e_n up to dimension.
        # Beyond dimension, p_n = -sum_(i=1)^dim e_i p_(n-i).
        terms = range(p) if p <= dim else range(1,dim+1)
        for k in terms:
            u, v = c[k], powers[p-k]
            for i, a in enumerate(u):
                if a:
                    for j in range(size-i):
                        result[i+j] -= a*v[j]
        if p <= dim:
            need(all(v%p==0 for v in result), "nonintegral characteristic polynomial")
            c.append([v//p for v in result])
        else:
            need(min(result)>=0, "negative trace coefficient")
            powers.append(result)
    return powers


@lru_cache(maxsize=18)
def trace_powers(diag, n, degree, stop):
    # The integers do not depend on temperature. Reuse them at the
    # archived probe's temperature for a like-for-like comparison.
    return extend_powers(initial_powers(diag,n,degree),stop)


def open_trace(temp, delta, n, left, right, degree, stop, lam):
    """G_n[left,right] including half the on-site field at either fixed end."""
    t, d = Fraction(temp.lo,S), Fraction(delta.lo,S)
    need(temp.lo==temp.hi>0 and delta.lo==delta.hi>=0, "exact nonnegative fields only")
    q = lcm(10,2*d.denominator)
    j, field = -q//5, int(q*d/2)
    shift = (n+1)*abs(j)+n*field
    diag = []
    for state in range(1<<n):
        spins = [left]+[2*((state>>i)&1)-1 for i in range(n)]+[right]
        energy = j*sum(a*b for a,b in zip(spins,spins[1:]))+field*sum(spins[1:-1])
        diag.append(shift-energy)
    powers = trace_powers(tuple(diag),n,degree,stop)
    # Common denominator for the matrix exponential truncated at stop.
    ratio = 1/(q*t)
    a, b = ratio.numerator, ratio.denominator
    den = b**stop*factorial(stop)
    factors = [den]
    for p in range(1,stop+1):
        prev, rem = divmod(factors[-1],b*p)
        need(rem==0, "inexact factorial quotient")
        factors.append(prev*a)
    # At h=1 each entry is nonnegative; each coefficient is bounded by the
    # full row-sum tail times dimension. One fixed-point unit suffices.
    m = ratio*(max(diag)+n*q//2)
    need(2*m<=stop+2 and 2*(1<<n)*S*m**(stop+1)<factorial(stop+1),
         "increase matrix exponential order")
    offset = I(scaled(Fraction(shift,q)))+delta*(left+right)/4
    norm = (-offset/temp).exp()/power(lam,n+1)
    out = []
    for k in range(degree+1):
        total = sum(v[k]*f for v,f in zip(powers,factors,strict=True))
        num = S*total*(q//2)**(2*k)
        out.append(I(num//den,-(-num//den)+1)*norm)
    return out


def zero_block(temp, delta):
    u,v = ((-(J+s*delta/2)/temp).exp() for s in (-1,1))
    w = (J/temp).exp()
    lam = (u+v+((u-v)*(u-v)+4*w*w).sqrt())/2
    return lam,[a/lam for a in (u,w,w,v)]


def convolution(a,b):
    return [sum((a[j]*b[k-j] for j in range(k+1)),ZERO) for k in range(len(a))]


def segment_moments(temp, delta, degree, stop):
    """M_j=B D^(j-1) B* is a run of j nonconstant paths. M_0=A."""
    lam, a = zero_block(temp,delta)
    g = [[[v]+[ZERO]*degree for v in a]]
    moments = [g[0]]
    for n in range(1, degree+1):
        u,w,v = (open_trace(temp,delta,n,l,r,degree,stop,lam)
                 for l,r in ((-1,-1),(-1,1),(1,1)))
        gn = [u,w,w,v]
        g.append(gn)
        mn = [list(p) for p in gn]
        # First return to a constant path decomposes the n+1 bonds.
        for j in range(n):
            for l in (0,1):
                for r in (0,1):
                    for t in (0,1):
                        terms = convolution(moments[j][2*l+t],g[n-1-j][2*t+r])
                        mn[2*l+r] = [x-y for x,y in zip(mn[2*l+r],terms)]
        for p in mn:
            need(all(x.sign()==0 for x in p[:n]), "missing low-order cancellation")
            p[:n] = [ZERO]*n
            need(all(x.lo>0 for x in p[n:]), "expected positive moment coefficients")
        moments.append(mn)
    return moments


def response(moments, temp):
    """Return the polynomial [x^k] R, x=h^2, by formal series division."""
    degree = len(moments)-1
    leading = [p[0] for p in moments[0]]
    gap = 2-leading[0]-leading[3]
    need(gap.lo>0, "zero-field degeneracy")
    # det(U I - A - sum_j M_j U^-j) = 0, U(0)=1.
    # At order k the only unknown term is gap*U_k.
    u = [ONE]
    log_u = [ZERO]
    for k in range(1,degree+1):
        u.append(ZERO)
        inv = [ONE]
        for n in range(1,k+1):
            inv.append(-sum((u[i]*inv[n-i] for i in range(1,n+1)),ZERO))
        invpower = [ONE]+[ZERO]*k
        mat = [list(u),[ZERO]*(k+1),[ZERO]*(k+1),list(u)]
        for j in range(k+1):
            for idx,poly in enumerate(moments[j]):
                mat[idx] = [x-y for x,y in zip(mat[idx],convolution(invpower,poly))]
            invpower = convolution(invpower,inv)
        det = convolution(mat[0],mat[3])[k]-convolution(mat[1],mat[2])[k]
        u[k] = -det/gap
        log_u.append(u[k]-sum((i*log_u[i]*u[k-i] for i in range(1,k)),ZERO)/k)
    return [temp*v for v in log_u[1:]]


def derivative(c):
    return [i*v for i,v in enumerate(c) if i]


def polynomial(c, x):
    val = ZERO
    for v in reversed(c):
        val = val*x+v
    return val


def errors(x, order, radius2, bound):
    """Cauchy tail for R and two derivatives with respect to x."""
    need(x.lo>=0 and x.hi<radius2.lo and order>=3, "outside disk")
    q = x/radius2
    g = 1/(1-q)
    c = bound/power(radius2,order+1)
    e0 = c*power(x,order)*g
    e1 = c*power(x,order-1)*(order+q*g)*g
    e2 = c*power(x,order-2)*(order*(order-1)+2*order*q*g+2*power(q*g,2))*g
    return [I(-v.hi,v.hi) for v in (e0,e1,e2)]


def bracket(c, cutoff, radius2, bound):
    """Use strict concavity of R(x) to isolate its maximizer on the segment."""
    diff = derivative(c)
    dd = derivative(diff)
    squared = cutoff*cutoff
    need(squared.lo==squared.hi, "unsupported cutoff rounding")
    xmax = squared.lo
    curvature = polynomial(dd,I(0,xmax))+errors(I(xmax),len(c),radius2,bound)[2]
    need(curvature.hi<0, "curvature unresolved")

    def slope(point):
        x = I(point)
        return polynomial(diff,x)+errors(x,len(c),radius2,bound)[1]

    need(slope(0).lo>0 and slope(xmax).hi<0, "missing maximum")
    intervals = []
    for positive in (True,False):
        low, high = 0,xmax
        while high-low>1:
            m = (low+high)//2
            v = slope(m)
            if (v.lo>0 if positive else v.hi>=0):
                low = m
            else:
                high = m
        intervals.append(low if positive else high)
    x = I(*intervals)
    s1,s2 = slope(x.lo),slope(x.hi)
    need(0<x.lo<=x.hi<xmax and s1.lo>0>s2.hi, "inconsistent enclosure")
    # Evaluate at midpoint and bound the rise to the maximum by strict
    # concavity, R(x*)-R(mid) <= R'(mid) (x*-mid).
    mid = I((x.lo+x.hi)//2)
    err = errors(mid,len(c),radius2,bound)[0]
    correction = (x-mid)*slope(mid.lo)
    gain = mid*polynomial(c[1:],mid)+err+I(0,correction.hi)
    need(gain.lo>0, "positive advantage unresolved")
    a = c[0]
    rmax = a+gain
    g = 1/(4*rmax.sqrt())
    depth = gain/(4*a.sqrt()*rmax.sqrt()*(a.sqrt()+rmax.sqrt()))
    return dict(degree=len(c),cutoff=fmt(cutoff.lo),computed_to_x=fmt(xmax),
                curvature=curvature.pair(),slopes=[s1.pair(),s2.pair()],x=x.pair(),
                gain=gain.pair(),g_local=(1/(4*a.sqrt())).pair(),g=g.pair(),
                h=x.sqrt().pair(),jump=(x*rmax).sqrt().pair(),depth=depth.pair())


def annulus_bound(c, left, right, radius2, bound):
    """Enclose (R-a)/x^2 on the overlap with the outer-field search."""
    lo, hi = power(left,2),power(right,2)
    x = I(lo.lo,hi.hi)
    # E_0(x)/x^2 is increasing on the positive real interval.
    rem = errors(hi,len(c),radius2,bound)[0]/(hi*hi)
    test = c[1]/x+polynomial(c[2:],x)+rem
    need(test.hi<0,"unresolved annulus")
    return dict(h=[fmt(left.lo),fmt(right.hi)],normalized_difference=test.pair())


def prepare(temp,delta,degree,stop):
    t,d = I(scaled(temp)),I(scaled(delta))
    need(degree==6 and stop>=1<<degree,"fixed proof degree")
    m = segment_moments(t,d,degree,stop)
    c = response(m,t)
    low = sextic_box(t,d)
    for v,key in zip(c[:3],("a2","a4","a6"),strict=True):
        need((v+low[key]).sign()==0, "coefficient cross-check")
    r,z,margin,_,_ = trace_disk(t,d)
    radius2 = r*r
    bound = t*(z+z*z/(2*(1-z)))
    metadata = dict(T=fmt(t.lo),delta=fmt(d.lo),degree=degree,stop=stop,
                    coefficients_R=[v.pair() for v in c],
                    independent={k:v.pair() for k,v in low.items()},
                    radius=fmt(r.lo),circle=fmt(z.lo),margin=fmt(margin.lo),bound=fmt(bound.hi))
    return c,radius2,bound,metadata


def certify(delta, degree=6, stop=320):
    c,radius2,bound,metadata = prepare(TEMP,delta,degree,stop)
    h5,h6,end = map(lambda h:I(scaled(h)), (".03",".05",".08"))
    coarse = bracket(c[:5],h5,radius2,bound)
    fine = bracket(c,h6,radius2,bound)
    for key in ("x","gain","g","depth","h","jump"):
        a,b = map(scaled,coarse[key])
        u,v = map(scaled,fine[key])
        need(a<=u<=v<=b,"non-nested brackets")
    return dict(**metadata,coarse=coarse,fine=fine,
                annulus=annulus_bound(c,h6,end,radius2,bound))


def archived_probe(delta, path):
    """Same printed T,h as the ED archive. No field reoptimization."""
    old=json.loads(path.read_bytes(),parse_float=str)
    p=old["parameters"]
    need(p["N"]==14 and p["J"]=="-0.2" and p["omega"]=="1.0"
         and scaled(p["Delta"])==scaled(delta), "archived parameters")
    c,radius2,bound,metadata=prepare(p["T"],delta,6,320)
    h=I(scaled(p["h"]))
    need(0<h.lo<scaled(".05"), "probe outside small field")
    x=h*h
    gain=x*polynomial(c[1:],x)+errors(x,len(c),radius2,bound)[0]
    need(gain.lo>0, "archived probe unresolved")
    a=c[0]
    ge=1/(4*(a+gain).sqrt())
    gl=1/(4*a.sqrt())
    depth=gl-ge
    need(depth.lo>0,"archive depth sign")
    return dict(**metadata,h=p["h"],g_equal=ge.pair(),g_local=gl.pair(),
                depth=depth.pair(),ed_depth=old["values"]["observed_depth_below_g_local"],
                nlce_depth=(I(scaled(p["g_local"]))-I(scaled(
                    old["existing_reference"]["nlce_g_equal_aitken"]))).pair(),
                reference=path.relative_to(ROOT).as_posix())


def evaluate():
    src=Path(__file__).resolve()
    files=[src]+[src.with_name("ft_tc_"+s+".py") for s in ("enclosure","pair_trace","sextic_box")]
    rows,archive=[],[]
    for delta in DELTAS:
        trace_powers.cache_clear()
        point=certify(delta)
        rows.append(point)
        print(point["delta"],point["fine"]["depth"],flush=True)
        if delta in DELTAS[:3]:
            path=ROOT/"results/runs/2026-11-23-ft-tc-32gb-n14"/f"ed-N14-Delta0{delta}.json"
            archive.append(archived_probe(delta,path))
            files.append(path)
    trace_powers.cache_clear()
    return dict(seed=None,J="-0.2",omega="1",scale=str(S),
                scope="0 <= h <= 0.08 only; outer-field exclusion required",
                base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files},rows=rows,archive=archive)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    out=ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    result=evaluate()
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(result,stream,allow_nan=False,indent=2)
        stream.write("\n")
