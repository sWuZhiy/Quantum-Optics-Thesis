"""Anti-concentration of a finite-ring calorimetric measurement.

The energy marginal is unchanged if a virtual position projection is
made after the energy measurement. Its nonnegative contribution isolates
the desired chamber in tilted partition functions.
"""
import argparse
from pathlib import Path
from ft_tc_crossing_roots_detect_cubic import (
    I,S,ZERO,ONE,D,G,K0,X,H0,H1,TR,FAR,MLOW,SLOPE,NEAR2,FILES,OUT,HERE,PROOF,
    Static,outer,scaled,pt,fmt,power,demand,lower,upper,mid,load,write,provenance,
    prove,verified,box,expminus,encode,reference,ln,thermal_requirement,DESIGN,
    gain,factor,PI,point,gaussians)

BASE=19000000000
RISK=pt(".05")
CONTRAST=pt(".0004")
N_GATE=pt(".006")
N_IN=pt(".004")
S_GATE=(pt(".0655"),pt(".0700"))
S_IN=pt(".048")
TINY=pt("1e-50")
DEPS=(*PROOF,"crossing_roots_detect_pressure","crossing_roots_detect_joint",
      "crossing_roots_detect_cubic","crossing_roots_response","crossing_scaling_response",
      "crossing_roots_detect_modes","crossing_roots_detect_concentration")


def chamber_dist(a,ordered):
    x=a["x"]
    r=dict(a)
    if ordered:
        w=lower(x*S_IN)
        q=(x+a["w"]).sqrt()
        pieces=(S_GATE[0]-(x-a["w"]).sqrt(),q-S_GATE[1],
                (x-w).sqrt()-S_GATE[0],S_GATE[1]-(x+w).sqrt())
        r["w"]=w
    else:
        q=a["z"].sqrt()
        pieces=(q-N_GATE,N_GATE-N_IN)
        r["z"]=N_IN*N_IN
    d=I(min(p.lo for p in pieces))
    demand(d.lo>0 and r["w"].hi<=a["w"].lo and r["z"].hi<=a["z"].lo,"tag gap")
    return d,q,r


def partial(raw,ordered,n=BASE):
    b=1/raw["T"]
    a=raw["well"]
    d,H,inside=chamber_dist(a,ordered)
    e=a["energy"] if ordered else ZERO
    mode=factor(b,G,n,D,H,cap=CONTRAST)
    small=gain(b,G,n,D,H)
    # Lower mass of the inner static chamber, then subtract wrong-tag leakage.
    # Upper mass of the entire static chamber plus leakage from its exterior.
    lower_n,_,lower_s,_=gaussians(inside,n,b)
    _,upper_n,_,upper_s=gaussians(a,n,b)
    bot=(lower_s if ordered else lower_n)*small["factor"]
    top=(upper_s if ordered else upper_n)*NEAR2*mode["factor"]
    free=mode["free"]
    v,w=mode["var_y"],mode["var_dy"]
    bad=CONTRAST*CONTRAST/(2*v*n)
    amp=1+b/PI*(w/v).sqrt()
    path=3*d*d/(16*G*G*b)
    beta_loss=b*I(max(0,a["energy"].hi)-min(0,a["energy"].lo))
    rate=I(min(path.lo,bad.lo))-beta_loss
    demand(BASE<=n and (n*rate).lo>128*S and
           (FAR-TINY).lo>a["energy"].mag(),"tag tail")
    width=NEAR2*H0+TR*(H1-H0+1/(n*b*SLOPE))
    escape=2*(n*b/PI).sqrt()*width*free*(1+amp)*expminus(n*rate)
    # A single pair of constants covers every larger integer.
    pref=1/(1-(-b).exp())
    out=I((pref*(bot-escape)).lo,(pref*(top+escape)).hi)
    demand(out.lo>0,"labelled mass")
    return dict(ordered=ordered,H=H,d=d,modes=mode,gain=small,
                bad=bad,path=path,rate=rate,escape=escape,price=-b*e,factor=out)


def unconditioned(raw,ordered,n=BASE):
    # Upper partition function with the most favorable reference energy
    # in its leading well absorbed into the exponential.
    b=1/raw["T"]
    a=raw["well"]
    d=a["energy"]
    demand(d.sign() and (d.hi<0)==ordered and n>=BASE,"center winning chamber")
    e=lower(d) if ordered else ZERO
    _,nu,_,su=gaussians(a,n,b)
    a0,a1=(su,nu) if ordered else (nu,su)
    h=(a["x"]+a["w"]).sqrt()
    mode=factor(b,G,n,D,h,cap=CONTRAST)
    free=mode["free"]
    gap=b*(a["gap"]-e)
    far=b*(FAR-TINY-e)
    demand(min(gap.lo,far.lo)*n>S,"global mass monotonicity")
    scale=2*(n*b/PI).sqrt()
    other=a1*expminus(n*b*(-d if ordered else d))
    cores=NEAR2*(a0+other)
    tails=scale*(H0*NEAR2*expminus(n*gap)+
                 TR*(H1-H0+1/(n*b*SLOPE))*expminus(n*far))
    z=cores*mode["factor"]+tails*free+(cores+tails)*free*mode["bad"]
    return upper(z/(1-(-b).exp()))


def setup(model,base=BASE):
    src=verified(OUT/"cubic.json")["sides"][1]
    demand(src["edge"]=="exit","protocol")
    t,r=[box(src[y]) for y in ("t","tau")]
    q=box(src["q"])
    price=thermal_requirement(dict(t=t,tau=r,q=q))
    data=dict(base=base,t=t,tau=r,q=q,bg=price["bg"],minimum=price["lower_total"],
              b=[1/(t-r),1/(t+r)])
    data["center"]=record(model,data,ZERO)
    return data


def record(model,work,z):
    pair=[]
    rate=-z*(work["bg"]+work["q"])
    mass=ONE
    for j,b in enumerate(work["b"]):
        c=b+(z if j==0 else -z)
        raw=point(model,1/c,ONE,pt(".0046"))
        val=partial(raw,j==0,work["base"])
        rate+=reference(c)[0]-reference(b)[0]+val["price"]
        mass*=val["factor"]
        pair.append(dict(raw=raw,tag=val))
    return dict(z=z,pair=pair,rate=rate,mass=mass)


def shifted(model,work,s):
    return [record(model,work,s*j) for j in (-2,-1,1,2)]


def evaluate(work,rows,n,m,denom=None):
    z=work["center"]
    ref=upper(z["rate"])
    s=rows[2]["z"]
    if denom is None:
        v,w=[unconditioned(k["raw"],j==0,n) for j,k in enumerate(z["pair"])]
        denom=upper(v*w)
    demand(BASE<=work["base"]<=n<=m and s.lo>0,"size interval")
    def moment(r):
        return r["mass"]*((r["rate"]-ref)*I(n*S,m*S)).exp()
    a,b,c,d=[moment(y) for y in rows]
    mu=lower((b+c)/2)
    m0=upper(z["mass"])
    v=upper((2*m0+a+d)/4)
    y=s*m*work["q"]/20
    k=upper((y.exp()+(-y).exp())/2)
    g=mu-k*m0
    r=v-2*k*mu+k*k*m0
    price=lower(g*g/(denom*r)) if g.lo>0 and r.lo>0 else ZERO
    return dict(first=n,last=m,k=k,lower=mu,second=v,total=denom,g=g,r=r,
                failure=price)


# Integer ranges in units of 10^9. The domain start slightly overlaps the
# exchange lower bound. Thermodynamic boundaries are taken from roots.json.
PLANS=[(19,55,"2.8e-5"),(55,185,"1.35e-5"),(185,510,"7.5e-6"),
       (510,865,"5.35e-6")]


def cover(work,rows,n,m):
    cache={}
    def visit(i,j):
        v=cache.get(i)
        if v is None:
            a,b=[unconditioned(k["raw"],l==0,i)
                 for l,k in enumerate(work["center"]["pair"])]
            v=cache[i]=upper(a*b)
        x=evaluate(work,rows,i,j,v)
        if x["failure"].lo>RISK.hi:
            return [x]
        demand(i<j,"anti-concentration gap at "+str(i))
        k=(i+j)//2
        return visit(i,k)+visit(k+1,j)
    return visit(n,m)


def run():
    model=load(HERE/"nodes.json.gz")
    groups=[]
    current=BASE
    for i,(a,b,s) in enumerate(PLANS):
        first=a*10**9
        last=b*10**9-int(i+1<len(PLANS))
        demand(current==first,"gap between ranges")
        work=setup(model,first)
        demand(work["minimum"]>=BASE,"exchange requirement")
        rows=shifted(model,work,pt(s))
        spans=cover(work,rows,first,last)
        demand(spans[0]["first"]==first and spans[-1]["last"]==last and
               all(l["last"]+1==r["first"] for l,r in zip(spans,spans[1:])),"nonadjacent slabs")
        weakest=I(min(q["failure"].lo for q in spans))
        print(a,b,len(spans),weakest.pair()[0][:12],flush=True)
        groups.append(encode(dict(design=work,moments=rows,spans=spans,s=s,
                                  first=first,last=last,minimum_failure=weakest)))
        current=last+1
    files=(*FILES,OUT/"cubic.json")
    return dict(**provenance(DEPS,files),passed=True,delta=D.pair(),g=G.pair(),
                n_minimum=current,range=groups,normal=N_GATE.pair(),
                ordered=encode(S_GATE),scope="Second protocol, hot minus cold energy "
                "at exit, one preparation per temperature, 5 percent relative error "
                "after the specified subtraction. Necessary size, not a sufficiency claim.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
