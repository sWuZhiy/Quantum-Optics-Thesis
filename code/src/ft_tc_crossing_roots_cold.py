"""Cold normal phase via a subtracted periodic trace and a ground-state gap.

The periodic trace is an upper bound for the pressure of the infinite
chain. The second eigenvalue is retained, including its zero-field value.
"""
import argparse
from functools import lru_cache
import gzip
import json
from math import factorial
from pathlib import Path

from ft_tc_crossing_roots_ring import BASE,K,STEPS,S as RAW_SCALE
from ft_tc_crossing_roots_schur import INPUT,power_eval
from ft_tc_enclosure import I,S,ONE,ZERO,fmt,scaled
from ft_tc_global_report import ROOT,sha,write
from ft_tc_scale_field import power,provenance
from ft_tc_scaleup_field_fold import pt,demand

COLD=INPUT.parent/"cold"
N=8
HI=pt(".56")
SMALL=pt(".015")
TINY=pt(".0001")
B1=pt("12.5")
B2=pt("28")
# Adjacent boundaries of certificates for medium and large fields.
SEAMS=((".14",".156",".11"),(".156",".16",".18"),
       (".16",".164",".21"),(".164",".17",".24"))
CENTRES={4:pt(".425193"),5:pt(".4300436")}
HALFWIDTH=pt("1e-8")


def params(z):
    d=pt(f".0{z}")
    g=CENTRES[z]+HALFWIDTH
    k=1/(16*g*g)
    demand(16*k.lo*k.lo*HI.lo>S**3,"large field")
    return d,g,k


def trace_path(z):
    return COLD/str(z)/"periodic.json.gz"


def read(z):
    data=json.loads(gzip.decompress(trace_path(z).read_bytes()))
    src=ROOT/"code"/"src"/"ft_tc_crossing_roots_ring.py"
    demand((data["hashes"],data["base"],data["delta"],data["n"],data["depth"],data["order"],
            data["scale_digits"],data["seed"],data["J"])==
           ({src.relative_to(ROOT).as_posix():sha(src)},BASE,f".0{z}",N,STEPS,K,85,None,"-0.2"),
           "periodic source")
    u=data["values"]
    demand(len(u)==STEPS+1 and all(len(row)==K+1 for row in u) and STEPS==400 and
           K==58 and RAW_SCALE==10**85,"trace shape")
    # Only upper endpoints are needed because beta is positive.
    return list(zip(*[[hi for lo,hi in row] for row in u]))


def horner(coeff,b):
    v=coeff[-1]
    for p in range(STEPS,0,-1):
        v=coeff[p-1]-(-v*b//(p*S))
    return I(-(-v*S//RAW_SCALE))


def normalizer(d,beta):
    v=(-d*beta).exp()
    w=(-(pt(".8")+d)*beta/2).exp()
    return (1+v+((1-v)*(1-v)+4*w*w).sqrt())/2


def tails(c,x):
    demand(c.hi<=B2.hi and (x.hi<=SMALL.hi or c.hi<=B1.hi) and
           (c*(pt("1.8")+4*x.sqrt())).hi<67*S,"absolute matrix tail")
    p=2**9*67**401
    demand(p*S<factorial(401),"integer trace p-tail")
    j=K+1
    r=(4*c)*(4*c)*x/((2*j+1)*(2*j+2))
    demand(r.hi<S,"Dyson majorant")
    f=I(256*S)
    y=4*c*x.sqrt()
    for i in range(1,2*j+1):
        f=f*y/i
    return (I(1)+f/(1-r))/x


def certify_polynomial(p,a,b,level=0):
    value=power_eval(p,I(a,b)).lo
    if value>0:
        return value,1
    if level==12:
        return value,0
    m=(a+b)//2
    u,n=certify_polynomial(p,a,m,level+1)
    if not n:
        return u,0
    v,k=certify_polynomial(p,m,b,level+1)
    return min(u,v),n+k if k else 0


class Ring:
    def __init__(self,z):
        self.z=z
        self.d,self.g,self.k=params(z)
        self.raw=read(z)
        self.e=pt(".2")+self.d/2

    @lru_cache(None)
    def values(self,b):
        down=power((-self.e*I(b)).exp(),N)
        return [horner(row,b)*down for row in self.raw]

    def interval(self,b,c,x0,x1,absolute=False):
        demand(b.lo==b.hi and c.lo==c.hi and 0<b.lo<=c.hi and
               0<=x0.lo<x1.hi<=HI.hi,"domain")
        demand(not absolute or b.lo==c.hi,"absolute comparison beta")
        vals=self.values(b.lo)
        pos=ONE if absolute else power(normalizer(self.d,c),N)
        fac=ONE
        terms=[pos-vals[0]]
        for j in range(1,K+1):
            pos=pos*(N*self.k)/j
            fac=fac*c/(b*b)
            terms.append(pos-vals[j]*fac)
        # For the absolute comparison, safe to subtract the aggregate error as
        # a linear coefficient too, since the x^0 term uses the exact zero-field trace.
        err=tails(c,x1)
        if absolute:
            leading=power(normalizer(self.d,b),N)
            v=(-self.d*b).exp()
            second=power(1+v-normalizer(self.d,b),N)
            terms[0]=1-leading-second
        terms[1]=terms[1]-err/b
        p=terms if absolute else terms[1:]
        return certify_polynomial(p,(b*x0).lo,(c*x1).hi)

    def cover(self,a,b,x0,x1,level=0):
        q,n=self.interval(I(a),I(b),x0,x1)
        if n:
            return [dict(beta=I(a,b).pair(),n=n,margin=fmt(q))]
        demand(level<17,"periodic bound failed "+str((I(a,b).pair(),x0.pair(),fmt(q))))
        m=(a+b)//2
        return self.cover(a,m,x0,x1,level+1)+self.cover(m,b,x0,x1,level+1)

    def ultra(self):
        # beta >= 28, |h|<=.01. The first excited state is all up. The
        # remaining diagonal energies exceed the ground energy by >=.84.
        h=TINY.sqrt()
        a=pt(".8")+self.d
        v=I(4*S)
        shift=h*v
        e1=N*self.d-shift
        e2=a-shift
        demand(e1.lo>shift.hi and (B2*e1).lo>S and (B2*e2).lo>S,"spectral gaps")
        weight=(-B2*e1).exp()+254*(-B2*e2).exp()
        ground=2/(a-shift)
        excited=B2*v*v*weight/2
        slack=N*self.k-ground-excited
        demand(slack.lo>0,"ultracold exclusion")
        return dict(x=TINY.pair(),ground=ground.pair(),excited=excited.pair(),slack=slack.pair())

    def run(self):
        grid=[(pt(t1).inv(),pt(t0).inv(),pt(x),HI) for t0,t1,x in SEAMS]
        grid.extend([(pt(".14").inv(),B1,ZERO,HI),(B1,B2,ZERO,SMALL)])
        data=[]
        for lo,hi,x0,x1 in grid:
            tiles=self.cover(lo.lo,hi.hi,x0,x1)
            data.append(dict(beta=I(lo.lo,hi.hi).pair(),x=I(x0.lo,x1.hi).pair(),slabs=tiles))
            print(self.z,float(data[-1]["beta"][0]),len(tiles),flush=True)
        extra=[]
        for b,x0,x1 in ((B1,SMALL,HI),(B2,TINY,SMALL)):
            q,n=self.interval(b,b,x0,x1,True)
            demand(n>0,"absolute pressure")
            extra.append(dict(beta=b.pair(),x=I(x0.lo,x1.hi).pair(),n=n,margin=fmt(q)))
        return dict(delta=self.d.pair(),g_max=self.g.pair(),k=self.k.pair(),slabs=data,
                    absolute=extra,ultra=self.ultra())


def run():
    files=[trace_path(z) for z in (4,5)]
    code=("crossing_roots_ring","crossing_roots_cold","crossing_roots_schur","scale_field",
          "global_report","scaleup_field_fold","enclosure","open_trace")
    return dict(**provenance(code,files),passed=True,rows=[Ring(z).run() for z in (4,5)])


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
