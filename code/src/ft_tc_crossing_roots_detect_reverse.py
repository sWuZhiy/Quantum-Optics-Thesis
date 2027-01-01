"""Opposite finite-size responses of two optical thresholds on the same crossing."""
import argparse
from functools import lru_cache
from itertools import accumulate
from pathlib import Path

from ft_tc_crossing_roots_detect_static import (
    HERE,OUT,S,I,ZERO,ONE,pt,mid,scaled,demand,fmt,power,D,G,K0,PROOF,FILES,H0,H1,
    X,NEAR,TR,SLOPE,outer,Static,lower,upper,PI,load,write,provenance,prove,
    Fredholm,MOMENTS,positive,series)
from ft_tc_crossing_roots_detect import TEMPS,Mesh,decay
from ft_tc_crossing_roots_detect_pressure import encode
from ft_tc_crossing_roots_detect_modes import factor,gain
from ft_tc_crossing_levels import value
from ft_tc_crossing_fredholm import elementary_tail

RESP=("crossing_roots_response","crossing_scaling_response","crossing_roots_detect_modes")
DEPS=(*PROOF,*RESP,"crossing_roots_detect","crossing_roots_detect_pressure",
      "crossing_roots_detect_reverse")
ULIM=pt(".025")
SCALE=1000000
TAIL=(".16",".1625",".165",".1675",".17",".175",".18",".19",".20")


def shells(t):
    z=Fredholm(MOMENTS,".04",t.pair()[0],jets=0)
    plan=[pt(y) for y in TAIL]
    rows=[]
    for j,x in enumerate(plan):
        last=j==len(plan)-1
        y=H1 if last else plan[j+1]
        level=lower(value(z,K0,x*x)*pt(".97"))
        leaves=positive(z.level(K0,y*y,level),x*x,y*y)
        def visit(a,b):
            k=z.order+1
            p=series(z.z[1][0],b)+2*power(b,k)*elementary_tail(0,2,z.b,k,b)
            if (p*(2*z.b*(level-K0*a)).exp()).hi<2*S:
                return 1
            v=I((a.lo+b.lo)//2)
            demand(a.lo<v.lo<b.lo,"gap")
            return visit(a,v)+visit(v,b)
        rows.append(dict(x=x,y=y,D=level,lo=leaves,gap=visit(x*x,y*y)))
    demand(series(z.field(1,0,pt(".04")),pt(".04")).hi<scaled(".95")+S and
           2*power(pt(".95"),1024).hi<(NEAR-1).lo,"ring ratio")
    return rows


def loss(t):
    d=H0
    b=t.inv()
    upper0=factor(b,G,SCALE,D,d,cap=ULIM)
    lower0=gain(b,G,SCALE,D,d,conditioned=True)
    full=gain(b,G,SCALE,D,d)
    return dict(gauge=upper0,kubo=lower0,full=full,tail=shells(t))


class Distribution:
    def __init__(self,model,t,m):
        self.grid=Mesh(model,t,m)
        self.t=t
        self.b=t.inv()
        self.step=self.grid.step
        self.estimate=loss(t)
        a=self.estimate["gauge"]
        u=self.estimate["kubo"]
        self.high=a["factor"]
        self.free=a["free"]
        self.bad=a["bad"]*a["free"]
        self.low=u["factor"]
        self.full=self.estimate["full"]["factor"]
        self.var=upper(16*G*G*a["variance"])
        self.bare=upper(16*G*G*u["base"])

    @lru_cache(maxsize=18)
    def far(self,n):
        total=ZERO
        for j,r in enumerate(self.estimate["tail"]):
            last=j+1==len(TAIL)
            price=self.b*r["D"]-self.grid.ell
            width=r["y"]-r["x"]+(1/(n*self.b*SLOPE) if last else ZERO)
            total+=(TR if last else NEAR)*width*decay(price.lo*n)
        return upper(total/self.step)

    @lru_cache(maxsize=8)
    def row(self,n,hi):
        y=self.grid.weights(n,hi)
        return y,[0,*accumulate(y)]

    @lru_cache(maxsize=4)
    def offsets(self,n,var):
        d=(self.step*self.step/I(var)).lo
        out=[]
        for i in range(self.grid.m):
            if n*i*i*d>32*S:
                break
            out.append(-(-decay(n*i*i*d).hi//2))
        return out

    @lru_cache(maxsize=700)
    def probability(self,n,m,t):
        demand(SCALE<=n<=m and t.lo==t.hi and 0<t.hi<H0.lo,"range")
        k,r=divmod(t.lo,self.step.lo)
        demand(not r,"align threshold")
        a,sa=self.row(m,False)
        b,sb=self.row(n,True)
        def err(weights,total,var,left):
            # Include the opposite tail at every point and the common cutoff.
            values=self.offsets(n,var.hi)
            s=0
            for i,e in enumerate(values):
                j=k-1-i if left else k+i
                if j<0 or j>=len(weights):
                    break
                s+=e*weights[j]
            demand((n*t*t/var).lo>32*S,"distant sign")
            return I(-(-s//S))+2*I(total)*decay(32*S)
        below_low=self.low*(I(sa[k])-err(a,sa[-1],self.bare,True))
        above_low=self.low*(I(sa[-1]-sa[k])-err(a,sa[-1],self.bare,False))
        tail=self.far(n)
        bad=self.bad*(NEAR*I(sb[-1])+tail)
        # On the complement of the restricted gauge use the free bridge.
        # In q units, Var(z0-filtered z(t)) <= 4 Var(z0) = beta/3.
        demand((3*n*(H0-t)*(H0-t)/(16*G*G*self.b)).lo>32*S,"exterior")
        below_up=self.high*NEAR*(I(sb[k])+err(b,sb[-1],self.var,False))+bad
        below_up+=self.free*tail*decay(32*S)
        above_up=self.high*NEAR*(I(sb[-1]-sb[k])+err(b,sb[-1],self.var,True))
        above_up+=self.free*tail+bad
        demand(min(below_low.lo,above_low.lo)>0,"probability resolution")
        h=above_low/(above_low+below_up)
        l=above_up/(above_up+below_low)
        return I(h.lo,l.hi)


def make(m=1600):
    model=load(HERE/"nodes.json.gz")
    return [Distribution(model,pt(t),m) for t in TEMPS[:2]]


def restoration(a,b,n):
    # Opposite thermal ordering will be ruled out for every larger integer.
    l,r=pt(".08"),pt(".123")
    low=a.grid
    high=b.grid
    rates=[]
    for j,raw in enumerate(low.values):
        y=I(max(0,l.lo-(j+1)*low.step.hi))
        rates.append(raw.lo+(y*y/a.var).lo)
    cut=min(min(rates),(a.b*pt("1.5e-7")-low.ell).lo)
    demand(all((a.b*c["D"]-low.ell).lo>=cut for c in a.estimate["tail"]),"far")
    margin=cut*2//5
    left=low.weights(n,False)
    z=I(sum(q for j,q in enumerate(left) if low.values[j].hi<=margin))
    wrong=I(sum(decay(n*y).hi for y in rates))*NEAR
    demand(z.lo>0 and cut>2*margin>0 and n>=SCALE,"asymptotic tilt")
    upper_a=(a.high*wrong+a.free*a.far(n))/(a.full*z)+a.bad
    # Keep separate the Gaussian crossing tail, whose exponent is linear in N.
    var=a.estimate["gauge"]["var_y"]
    demand((ULIM*ULIM/(2*var*SCALE)).lo>cut,"free bridge decay")
    need=pt(".0008")
    keep=I(sum(q for j,q in enumerate(high.weights(n,False))
               if high.values[j].hi<=margin and j*high.step.lo>=(r+need).hi))
    total=I(sum(high.weights(n,True)))*NEAR
    zup=total*b.high+b.free*b.far(n)+b.bad*(total+b.far(n))
    lower_b=b.low*keep*(1-decay(n*(need*need/b.bare).lo))/zup
    return dict(n=n,A=upper(upper_a),B=lower(lower_b),cut=I(cut),margin=I(margin))


def geometry(model):
    out=[]
    for t,points in zip(TEMPS[:2],[(".13",".134",".14"),(".123",".1244",".126")]):
        f=Static(model,pt(t))
        h=[pt(v) for v in points]
        left,p,right=[f.pressure(z*z/X)/f.b for z in h]
        demand(p.hi<min(left.lo,right.lo),"interior well")
        proof=[]
        if t==TEMPS[1]:
            demand(p.hi<0,"ordered")
            sign=f.level(ONE,upper(p),ZERO,ZERO)[0]
            proof=[prove(sign,ZERO,h[0]*h[0],1),prove(sign,h[2]*h[2],X,1)]
        else:
            demand(p.lo>0,"normal")
        out.append(dict(T=t,h=h,D=[left,p,right],outside=proof))
    return out


BANDS=[(scaled(".08"),scaled(".084"),1),(scaled(".12"),scaled(".123"),-1)]


def test_band(a,b,n,m,jump=scaled(".0002"),recover=False):
    cache={}
    def prob(x,t):
        key=x,t
        if key not in cache:
            cache[key]=x.probability(n,m,I(t))
        return cache[key]
    result=[]
    for x,y,s in BANDS:
        u,v=(b,a) if (s>0 or recover) else (a,b)
        mar=[(prob(u,min(t+jump,y))-prob(v,t)).lo for t in range(x,y,jump)]
        result.append(fmt(min(mar)))
    return dict(first=n,last=m,gaps=result)


def cover(a,b,n,m,recover=False):
    row=test_band(a,b,n,m,recover=recover)
    if min(map(scaled,row["gaps"]))>0:
        return [row]
    demand(n<m,"contrast "+str(row))
    k=(n+m)//2
    return cover(a,b,n,k,recover)+cover(a,b,k+1,m,recover)


def interval(a,b,n,m,step,recover=False):
    return [row for i in range(n,m+1,step) for row in
            cover(a,b,i,min(i+step-1,m),recover)]


def run():
    a,b=make()
    wells=geometry(load(HERE/"nodes.json.gz"))
    samples=[]
    for n in (2000000,3000000,5000000,12000000):
        obs=[]
        for h in (".082",".113",".12"):
            t=pt(h)
            p=a.probability(n,n,t)
            q=b.probability(n,n,t)
            obs.append(dict(threshold=h,cold=p,hot=q,change=q-p))
        if n==2000000:
            demand(obs[0]["change"].lo>0 and obs[1]["change"].hi<0,"crossing gates")
        samples.append(dict(n=n,tests=obs))
    reversed_rows=interval(a,b,2000000,4000000,200000)
    normal_rows=interval(a,b,9000000,19999999,2000000,recover=True)
    for rows,i,j in ((reversed_rows,2000000,4000000),(normal_rows,9000000,19999999)):
        demand(rows[0]["first"]==i and rows[-1]["last"]==j and
               all(u["last"]+1==v["first"] for u,v in zip(rows,rows[1:])),"size gaps")
    final=restoration(a,b,20000000)
    demand(final["B"].lo>final["A"].hi,"permanent ordering")
    code=(*DEPS,"crossing_roots_detect_pressure")
    return dict(**provenance(code,FILES),passed=True,delta=D.pair(),g=G.pair(),
                T=list(TEMPS[:2]),samples=encode(samples),wells=encode(wells),
                modes=encode([a.estimate,b.estimate]),mesh=a.grid.m,
                bands=[[fmt(l),fmt(h),s] for l,h,s in BANDS],width=".0002",
                inversion=reversed_rows,recovery=normal_rows,permanent=encode(final),
                scope="Single-threshold exact position probability on the complete ring. "
                      "In the inversion slabs the low gate rises and the high gate falls. "
                      "In recovery and permanently thereafter both gates rise.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
