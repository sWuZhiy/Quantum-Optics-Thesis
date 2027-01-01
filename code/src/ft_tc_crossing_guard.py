"""Interval exclusion of remote competing wells on the continuous turn locus.

The five-minor partial sum is a lower bound, and the quadratic term is
taken from the independent quartic-sign calculation. All x and positive T
on this curve, including the point of order change, are considered.
"""
from functools import lru_cache
from math import comb,factorial
import argparse
import json
import zlib
import hashlib
from pathlib import Path

from ft_tc_crossing_atlas import I,S,ONE,ZERO,TOP,Jet,mid,pm,stationary,split
from ft_tc_crossing_locus import CODES,perron,tube
from ft_tc_crossing_fredholm import pt,scaled,fmt,power,exp,tail,lower,upper,demand
from ft_tc_crossing_minors import A,K,COUNT,FILES,BASE,sha
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write

CODE = (*CODES,"crossing_minors","crossing_guard")
DEG = 27
W = 10**30
XMAX = pt("1.07")
UMIN = pt(".234")
PMAX = pt("1.70")
EPS = I(0,scaled("1e-14"))


def retrieve(folder):
    meta = verified(folder/"record.json")
    demand(meta["base"]==BASE and (meta["A"],meta["K"],meta["nodes"])==(A,K,COUNT),
           "input degrees")
    raw = zlib.decompress((folder/"minors.z").read_bytes())
    demand(hashlib.sha256(raw).hexdigest()==meta["raw"] and
           sha(folder/"minors.z")==meta["compressed"],"packed minors")
    out = {}
    for n,table in enumerate(json.loads(raw)):
        if not n: continue
        for a,k,j,b in table:
            demand(0<=a<=A and 0<=j<=a and max(0,n-2)<=k<=K and b>0,"indices")
            # Evaluate in t/4,z/.55. Only the second axis needs a scale factor.
            u = b*11**j*W//(20**j*factorial(a+2*k)*factorial(n))
            if u: out.setdefault((n,k),[]).append((a,j,u))
    demand(all(sum(x[-1] for x in row)<10**10*W for row in out.values())
           and len(out)==5*(K+1)-6,"minor support")
    return out


@lru_cache(maxsize=512)
def powers(t,m):
    demand(0<=t<=m,"scaled argument")
    v = [W]
    for _ in range(A):
        v.append(v[-1]*t//m)
    return v


def raw_values(data,t,z,grad):
    x,y = powers(t,4*S),powers(z,TOP.lo)
    out = {}
    for key,rows in data.items():
        s=p=q=0
        if grad:
            for i,j,a in rows:
                w = a*x[i]
                s += w*y[j]
                if i: p += a*i*x[i-1]*y[j]
                if j: q += w*j*y[j-1]
        else:
            s = sum(a*x[i]*y[j] for i,j,a in rows)
        out[key] = s//W,p//(4*W),q*20//(11*W)
    return out


def cap():
    """Controls positive raw Taylor degrees a>=49, values and first derivatives."""
    # t(1+2z)/4 <= 1.46 and n<=5. Drop the permutation denominator.
    y = pt("7.3")
    lim = tail(y,A)
    vals = [(1<<n)*n**(2*k)*10*lim/factorial(2*k)
            for n in range(1,6) for k in range(K+1)]
    return I(max(y.hi for y in vals))


def cosh(x):
    return (exp(x)+exp(-x))/2


@lru_cache(maxsize=1)
def errors():
    r = XMAX/UMIN
    demand(S==W**2 and 4*(UMIN*XMAX).lo>S and A==48 and K==13 and COUNT==5,
           "degrees")
    demand((PMAX*cosh((pt(".6")/UMIN).sqrt())).hi<7*S and
           (PMAX*cosh(r.sqrt())*exp(pt("-.6"))).hi<7*S,"alternating")
    # Coefficient of cosh(sqrt(r))**n.
    def ck(n,k):
        return sum(comb(n,j)*(n-2*j)**(2*k) for j in range(n+1))*ONE/(
            (1<<n)*factorial(2*k))
    omitted = ZERO
    j = K+1
    for n in (1,3,5):
        e = power(PMAX,n)/factorial(n)
        ratio = n*n*r/((2*j+1)*(2*j+2))
        demand(ratio.hi<S,"cosh tail")
        a = ck(n,j)*power(r,j)*exp((5-n)*XMAX)/(1-ratio)
        b = sum(ck(n,k)*power(r,k)*tail((5-n)*XMAX,DEG+1-k) for k in range(j))
        omitted += e*(a+b)
    return upper(omitted/power(XMAX,3))


def derive(t,z):
    val = []
    for i in range(2):
        a,b = (ONE,ZERO) if i==0 else (ZERO,ONE)
        l,rho = perron(Jet(t,a),Jet(z,b))
        u = stationary(t,z,a,b)/Jet(t,a)
        val.append((l,u,rho))
    l,u,rho = val[0]
    return [(v.v,v.d,w.d) for v,w in zip(val[0][:2],val[1][:2])],rho.v


@lru_cache(maxsize=64)
def multiplier(n,k):
    # [X^j] ((-1)^n X^k exp[(5-n)X]).
    return [((5-n)**(j-k)*(-1)**n)*ONE/factorial(j-k) for j in range(k,DEG+1)]


def test(data,t,z,err):
    tc,zc = mid(t),mid(z)
    constants,rho = derive(t,z)
    (l,lt,lz),(u,ut,uz) = constants
    if u.lo<UMIN.lo or rho.hi+S>PMAX.lo or (t*(1+2*z)).hi>scaled("5.84"):
        return
    centre,_ = derive(tc,zc)
    lc,uc = centre[0][0],centre[1][0]
    a = raw_values(data,t.lo,z.lo,True)
    b = raw_values(data,t.hi,z.hi,True)
    c = raw_values(data,tc.lo,zc.lo,False)
    w = [[I(5**j*S)/factorial(j),ZERO,ZERO] for j in range(DEG+1)]
    pl,pu = [power(l,n) for n in range(6)],[power(u,k) for k in range(K+1)]
    cl,cu = [power(lc,n) for n in range(6)],[power(uc,k) for k in range(K+1)]
    for pair in a:
        n,k = pair
        v,vt,vz = (I(p,q)+err for p,q in zip(a[pair],b[pair]))
        center = (I(c[pair][0])+err)/(cl[n]*cu[k])
        norm = pl[n]*pu[k]
        dt = (vt-v*(n*lt/l+k*ut/u))/norm
        dz = (vz-v*(n*lz/l+k*uz/u))/norm
        for i,factor in enumerate(multiplier(n,k),k):
            if i<3 or factor.mag()==0: continue
            w[i][0] += factor*center
            w[i][1] += factor*dt
            w[i][2] += factor*dz
    co = [p+q*(t-tc)+r*(z-zc) for p,q,r in w[3:]]
    co[0] -= errors()
    v = ZERO
    for f in reversed(co):
        v = lower(f+I(0,XMAX.hi)*v)
    if v.lo>0:
        return dict(z=z.pair(),t=t.pair(),ratio=fmt(u.lo),trace=fmt(rho.hi+S),
                    margin=fmt(v.lo))


def part(data,t,z,err):
    rows = []
    def rec(t,z,n):
        demand(n<18,"guard refinement")
        if t is not None:
            row = test(data,t,z,err)
            if row:
                rows.append(row)
                return
        for u in split(z):
            trial = tube(u)
            rec(trial[-1] if trial else None,u,n+1)
    rec(t,z,0)
    return rows


def run(folder,reference):
    meta = verified(reference)
    data = retrieve(folder)
    err = I(0,cap().hi)+EPS
    out = []
    for row in meta["segments"]:
        if row["sign"]<0: continue
        vals = part(data,box(row["t"]),box(row["z"]),err)
        out.extend(vals)
        if len(out)%100==0: print(len(out),vals[-1]["z"][1],flush=True)
    demand(box(out[-1]["z"]).hi==TOP.hi and
           all(box(a["z"]).hi==box(b["z"]).lo for a,b in zip(out,out[1:])),"coverage")
    return dict(**provenance(CODE,[folder/"record.json",folder/"minors.z",reference]),
                passed=True,segments=out,cubic_remainder=errors().pair(),raw_error=err.pair(),
                scope="No nonzero field at the stationary threshold when the certified F>=0.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--sign",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    y = run(args.input.resolve(),args.sign.resolve())
    print(len(y["segments"]),y["cubic_remainder"],y["raw_error"])
    write(args.output,y)
