"""Exact low-degree transfer minors and an enclosure on the full turn locus."""
import argparse
from functools import lru_cache
from math import comb, factorial
from pathlib import Path

from ft_tc_crossing_moments import coefficients
from ft_tc_crossing_fredholm import tail, SOURCES
from ft_tc_crossing_atlas import (
    ONE,ZERO,I,S,E,TOP,CUT,Jet,mid,pm,split,scaled,write,
    stationary,provenance,demand
)
from ft_tc_upper_join import verified

CODES = (*SOURCES,"crossing_atlas","crossing_locus","upper_join",
         "scaleup_field_fold","sextic_box","global")
DEPTH = 64


def exact(depth=DEPTH):
    """p! n! [s^(p-2k) z^j y^(2k)] E_n, s=t/4, y=beta*h/2."""
    minors = [{(0,0,0):1}]
    rings = []
    for n in range(1,5):
        a = coefficients(n,(0,depth,depth,2))
        ring = {(p,k,j):q<<j for p,row in enumerate(a)
                for k,v in enumerate(row) for j,q in enumerate(v) if q}
        rings.append(sorted((p,k,j,q) for (p,k,j),q in ring.items()))
        w = {}
        for i in range(1,n+1):
            m = factorial(n-1)//factorial(n-i)*(-1)**(i-1)
            for (p,k,j),q in minors[n-i].items():
                u = q*m
                for pp,kk,jj,qq in rings[i-1]:
                    if p+pp>depth: break
                    if k+kk<=2:
                        key = p+pp,k+kk,j+jj
                        w[key] = w.get(key,0)+comb(p+pp,p)*u*qq
        w = {key:q for key,q in w.items() if q}
        demand(all(q>0 and k>=n-2 and j%2==0 for (_,k,j),q in w.items()),"Gram property")
        minors.append(w)
    return minors


def bounds():
    z = 5*(ONE/4+TOP/2)*4
    v = tail(z,DEPTH-4)
    # n<=4. 2^n n^(2k)/(2k)! < 200. derivative costs <11.
    demand((2200*v).hi < scaled("1e-12"),"minor series remainder")
    return v

# Exponents never exceed DEPTH. On [0,1] all powers are rounded down
# independently. For clarity use integers in units of W only for this dot.
W = 10**30
ERR = I(0,scaled("1e-15"))


def prepare(data):
    bounds()
    result = {}
    for n in range(1,5):
        for k in range(1,3):
            if k<n-2: continue
            rows = []
            for (p,h,j),b in data[n].items():
                if h!=k: continue
                i = p-2*k
                a = b*5**i*11**j*W//(4**i*20**j*factorial(p)*factorial(n))
                if a: rows.append((i,j,a))
            demand(sum(a for _,_,a in rows)<10**8*W,"coefficient sum")
            result[n,k] = rows
    return result


@lru_cache(maxsize=4096)
def powers(t,m):
    demand(0<=t<=m,"power domain")
    vals = [W]
    for _ in range(DEPTH):
        vals.append(vals[-1]*t//m)
    return vals


def evaluate(data,t,z):
    u,v = powers(t,5*S),powers(z,TOP.lo)
    out = {}
    for key,rows in data.items():
        r = dt = dz = 0
        for i,j,a in rows:
            w = a*u[i]
            r += w*v[j]
            if i: dt += a*v[j]*i*u[i-1]
            if j: dz += w*j*v[j-1]
        # S=W^2. Derivatives in t and z, not the scaled coordinates.
        out[key] = r//W,dt//(5*W),dz*20//(11*W)
    return out


def vectors(data,t,z):
    a,b = evaluate(data,t.lo,z.lo),evaluate(data,t.hi,z.hi)
    return {key:tuple(I(c,d)+ERR for c,d in zip(row,b[key])) for key,row in a.items()}


def perron(t,z):
    u = (t*z/2).exp()
    c,r = (u+1/u)/2,(u-1/u)/2
    g = (r*r+(-t).exp()).sqrt()
    return (t/4).exp()*(c+g),(c-g)/(c+g)


def function(v,t,z,j):
    """Return (1-rho) * 16 F/beta^3 at m=alpha."""
    a,b = Jet(t,ONE if j==1 else ZERO),Jet(z,ONE if j==2 else ZERO)
    lam,rho = perron(a,b)
    y = ONE
    # lambda(h)/lambda(0)=exp[u*(beta*h/2)^2+...]
    u = stationary(t,z,a.d,b.d)/a
    f = u*u*(3*rho-1)/2
    for i in range(1,5):
        y *= lam
        q = Jet(v[i,2][0],v[i,2][j])
        if i<=3:
            q -= i*u*Jet(v[i,1][0],v[i,1][j])
        f += (-1)**i*q/y
    return f

@lru_cache(maxsize=32)
def candidate(z):
    # Monotone-zero property already supplied by the atlas. This only
    # proposes a centre; the proof always encloses its residual separately.
    from ft_tc_crossing_atlas import scaled_deriv
    a,b = CUT.lo,CUT.hi
    for _ in range(12):
        i = (a+b)//2
        if scaled_deriv(I(i),I(z)).lo>0: a=i
        else: b=i
    t = I((a+b)//2)
    for _ in range(2):
        v = stationary(t,I(z))
        t = mid(t-v.d/v.dd)
    demand(CUT.lo<t.lo and t.hi<CUT.hi,"turn centre")
    return t


def cross(t,z):
    # Mixed derivative by symmetric polarization, using a direction
    # adapted to the relative scales of the coordinates.
    v = ONE/16
    return 4*(stationary(t,z,ONE,v).dd-stationary(t,z,ONE,-v).dd)


def tube(z):
    q = mid(z)
    p = candidate(q.lo)
    v = stationary(p,q)
    r = pm(z-q)
    d = -cross(p,q)/v.dd
    w = pm(2*d*r)+pm(2*r)+I(-10**41,10**41)
    for n in range(6):
        a = p+w
        if a.lo<CUT.lo or a.hi>CUT.hi:
            return
        h = stationary(a,z).dd
        if h.hi>=0:
            return
        c = -v.d/h
        slope = -cross(a,z)/h
        b = c+slope*r
        if w.lo<b.lo and b.hi<w.hi:
            return p,q,c,slope,p+b
        w = pm(b)*2
    return


def verify_cell(data,z,pivot):
    tube_data = tube(z)
    if not tube_data: return
    p,q,c,slope,t = tube_data
    # The segment from the approximate centre to the stationary point
    # lies in the rectangle used for derivative bounds.
    t = I(min(p.lo,t.lo),max(p.hi,t.hi))
    v = vectors(data,t,z)
    yt = function(v,t,z,1).d
    yz = function(v,t,z,2).d
    along = yz+yt*slope
    if pivot:
        if along.lo>0:
            return dict(z=z.pair(),t=t.pair(),sign=0,slope=along.pair())
        return
    scalar = {key:tuple(I(a)+ERR for a in vals) for key,vals in evaluate(data,p.lo,q.lo).items()}
    center = function(scalar,p,q,1).v
    y = center+yt*c+along*(z-q)
    if not y.sign(): return
    return dict(z=z.pair(),t=t.pair(),sign=y.sign(),bound=y.pair())


def seal(data,lo,hi,expected):
    result = []
    def rec(z,depth):
        demand(depth<30,"unresolved tube")
        if z.hi-z.lo<=scaled(".003"):
            row = verify_cell(data,z,not expected)
            if row:
                demand(row["sign"]==expected,"unexpected sign")
                result.append(row)
                return
        for b in split(z): rec(b,depth+1)
    rec(I(lo,hi),0)
    return result


def prove(path,atlas_path):
    from ft_tc_upper_join import box
    ref = verified(atlas_path)
    fold = verified(path)
    demand(ref["range"]==["0","0.44"],"atlas range")
    pivot = box(fold["delta"])/E
    lo,hi = scaled(".056023"),scaled(".056025")
    demand(lo<pivot.lo<pivot.hi<hi,"cross-root reference")
    data = prepare(exact())
    rows = []
    for l,r,sign in ((0,lo,-1),(lo,hi,0),(hi,TOP.hi,1)):
        parts = seal(data,l,r,sign)
        print(sign,len(parts),flush=True)
        rows.extend(parts)
    return dict(**provenance(CODES,[path,atlas_path]),passed=True,segments=rows,
                range=ref["range"],depth=DEPTH,
                scope="A single zero of a4 along the stationary normal threshold. "
                      "No claim of global onset along its entire length.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fold",type=Path,required=True)
    cli.add_argument("--atlas",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,prove(args.fold.resolve(),args.atlas.resolve()))
