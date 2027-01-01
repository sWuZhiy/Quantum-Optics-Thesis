"""A common single-shot optical classifier for all four thermal preparations.

The converse is for any temperature-blind decision function of the same
position quadrature, not just thresholds. Repeated shots are handled separately.
"""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_roots_detect_static import (
    HERE,OUT,S,I,ZERO,ONE,pt,mid,scaled,demand,fmt,power,D,G,K0,
    H0,X,H1,SLOPE,TR,FAR,N_MIN,NEAR,PROOF,FILES,outer,Static,lower,upper,
    gauge,PI,load,write,provenance)

TEMPS=(".2067",".2074",".2085",".2097")
CUTS=(".082",".113")
CAP=pt(".004")
LOOSE=pt(".55")
SHOTS=1
NGRID=1600
ALPHA=pt(".05")
FUNCTIONAL=("low","high","middle","low")
RELATED=(*PROOF,"crossing_roots_detect")


@lru_cache(maxsize=20000)
def decay(z):
    demand(z>=0,"decay argument")
    return I(-z).exp() if z<=32*S else I(0,I(-32*S).exp().hi)


def trial_probability(c):
    return upper((2/PI).sqrt()*decay((c*c/2).lo)/c)


def far_width(n,b,ell):
    """Half-axis mass after removing the same exponential as the mesh."""
    rate=FAR*b-ell
    demand(rate.lo>0,"outer relative cost")
    return TR*((H1-H0)+1/(n*b*SLOPE))*decay(n*rate.lo)


class Mesh:
    def __init__(self,model,t,m):
        self.t=t
        self.b=t.inv()
        self.step=H0/m
        self.m=m
        demand(self.step.lo==self.step.hi,"exact mesh")
        self.tail=outer(t)
        f=Static(model,t)
        costs=[f.pressure(I((j*self.step).lo,((j+1)*self.step).hi)*
                          I((j*self.step).lo,((j+1)*self.step).hi)/X) for j in range(m)]
        self.ell=I(min(v.lo for v in costs))
        self.values=[c-self.ell for c in costs]
        self.cache={}

    def weights(self,n,top=False):
        # Top density of each static cell or bottom density.
        key=n,top
        if key not in self.cache:
            self.cache[key]=([decay(v.lo*n).hi for v in self.values] if top else
                             [decay(v.hi*n).lo for v in self.values])
        return self.cache[key]

    def far(self,n):
        return upper(far_width(n,self.b,self.ell)/self.step)

    def one(self,index,n,l,r):
        """Bound a wrong label for every N>=n using an energy-ranked denominator."""
        modes=gauge(self.b,G,n,D,cap=CAP)
        v=8*G*G*modes["variance"]
        # A Gaussian in the upper mixture has variance <=v/N in h units.
        # Keep its escape exponent in the price of each individual cell.
        cost=[]
        for j,raw in enumerate(self.values):
            a=j*self.step.lo
            b=a+self.step.lo
            if index in (0,3):
                dist=l.lo-b
            elif index==1:
                dist=a-r.hi
            else:
                dist=min(a-l.hi,r.lo-b)
            y=I(max(0,dist))
            cost.append(raw.lo+(y*y/(2*v)).lo)
        rate=min(min(cost),(FAR*self.b-self.ell).lo)
        left=self.weights(n,False)
        low=I(sum(q for j,q in enumerate(left) if self.values[j].hi<=rate))
        bad=I(sum(decay(n*price).hi for price in cost))*NEAR+self.far(n)
        demand(low.lo>0,"no retained well")
        fail=bad/low*modes["factor"]+modes["bad"]*modes["free"]
        return dict(T=self.t.pair(),label=FUNCTIONAL[index],energy_margin=fmt(rate),
                    failure=fmt(fail.hi),static_ratio=fmt((bad/low).hi),
                    modes={k:v.pair() for k,v in modes.items()})

    def minorant(self,n,m,minvar):
        modes=gauge(self.b,G,n,D,cap=LOOSE if n<1000000 else pt(".02"))
        vmin=(minvar/modes["base"]).sqrt()
        total=I(sum(self.weights(n,True)))*NEAR+self.far(n)
        upper_mass=total*(modes["factor"]+modes["free"]*modes["bad"])
        # Each cell of static density supplies a submeasure convolved with a
        # common Gaussian on the position axis. Integrate the density in units
        # of the static cell width, before convolution.
        factor=(vmin/upper_mass).lo
        return [p*factor//S for p in self.weights(m,False)]


def witness(meshes,n,cuts=CUTS):
    l,r=map(pt,cuts)
    demand(l.lo>0 and r.lo>l.hi,"thresholds")
    tests=[u.one(i,n,l,r) for i,u in enumerate(meshes)]
    fail=sum(scaled(row["failure"]) for row in tests)
    return dict(n=n,shots=SHOTS,cuts=list(cuts),tests=tests,failure=fmt(fail))


def loss(meshes,n,m):
    demand(n>=N_MIN and m>=n,"size order")
    vmin=I(min(gauge(u.b,G,n,D,cap=LOOSE)["base"].lo for u in meshes))
    weighted=[z.minorant(n,m,vmin) for z in meshes]
    return I(sum(a+b+c+d-max(a+d,b,c) for a,b,c,d in zip(*weighted,strict=True)))


def exclude(meshes,n,m):
    p=loss(meshes,n,m)
    if power(1-p/4,4).hi<(1-ALPHA).lo:
        return [dict(first=n,last=m,loss=fmt(p.lo))]
    demand(n!=m,"nonexcluded size "+str(n))
    mid=(n+m)//2
    return exclude(meshes,n,mid)+exclude(meshes,mid+1,m)


def chunked(meshes,last):
    rows=[]
    n=N_MIN
    for k in (10000,100000,500000,1000000,2000000,5000000,10000000,20000000,30000000,last):
        m=min(k,last)
        if n<=m:
            rows.extend(exclude(meshes,n,m))
            n=m+1
    demand(rows[0]["first"]==N_MIN and rows[-1]["last"]==last and
           all(a["last"]+1==b["first"] for a,b in zip(rows,rows[1:])),"integer coverage")
    return rows


def meshes(m=NGRID,temperatures=TEMPS):
    model=load(HERE/"nodes.json.gz")
    return [Mesh(model,pt(t),m) for t in temperatures]


def run():
    demand(N_MIN==96 and CUTS==(".082",".113") and TEMPS==(".2067",".2074",".2085",".2097"),
           "one-shot protocol")
    x=meshes()
    # For the smaller rings the total thermal states themselves are too close.
    b=pt(TEMPS[1]).inv()-pt(TEMPS[2]).inv()
    jeffreys=b*(pt("1.5")*(N_MIN-1)+1)
    demand(jeffreys.hi<5*S,"temperature distinguishability")
    rows=chunked(x,38000000)
    good=witness(x,45500000)
    demand(scaled(good["failure"])<ALPHA.lo,"one-shot accuracy")
    return dict(**provenance(RELATED,FILES),passed=True,delta=D.pair(),g=G.pair(),
                T=list(TEMPS),classes=list(FUNCTIONAL),mesh=NGRID,
                far=[m.tail for m in x],nsmall=N_MIN-1,jeffreys=jeffreys.pair(),
                necessary=rows,sufficient=good,
                scope="Four independent one-shot position-quadrature measurements, "
                      "common decision rule without the thermal label. Any N above "
                      "the sufficient size and no N below the necessary cutoff.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    obj=run()
    print(len(obj["necessary"]),obj["sufficient"]["failure"])
    write(args.output,obj)
