"""Repeated independent quadrature readings for a smaller common ring."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_detect import (I,S,ZERO,ONE,G,D,X,H0,H1,TR,NEAR,SLOPE,TEMPS,
    OUT,CAP,ALPHA,RELATED,FILES,meshes,pt,scaled,fmt,lower,upper,gauge,demand,
    decay,power,provenance,write)
from ft_tc_crossing_roots_detect_static import Fredholm,MOMENTS,K0,positive,series
from ft_tc_crossing_fredholm import elementary_tail

# The final bin stops at .75. Pressure monotonicity controls h>.75.
FAR_PLAN=((".16","1.5e-7"),(".17","5e-7"),(".18","1e-6"),(".2","3e-6"))
CAP2=pt(".024")
RES=1<<22


def far(m):
    t=m.t.pair()[0]
    z=Fredholm(MOMENTS,".04",t,jets=0)
    plan=list(map(lambda q:tuple(map(pt,q)),FAR_PLAN))
    rows=[]
    for j,(x,d0) in enumerate(plan):
        y=plan[j+1][0] if j+1<len(plan) else H1
        leaves=positive(z.level(K0,y*y,d0),x*x,y*y)
        # A single p2 check works up to .2. For the last bin, subdivide.
        def visit(a,b):
            k=z.order+1
            p=series(z.z[1][0],b)+2*power(b,k)*elementary_tail(0,2,z.b,k,b)
            if (p*(2*z.b*(d0-K0*a)).exp()).hi<2*S:
                return 1
            v=I((a.lo+b.lo)//2)
            demand(v.lo>a.lo and v.hi<b.lo,"second root")
            return visit(a,v)+visit(v,b)
        rows.append(dict(x=x.pair(),y=y.pair(),D=d0.pair(),gap=visit(x*x,y*y),leaves=leaves))
    demand(series(z.field(1,0,pt(".04")),pt(".04")).hi<scaled(".95")+S
           and 2*power(pt(".95"),1024).hi<(NEAR-1).lo,"ring ratio")
    return rows


def rest(m,n):
    demand(n>=1024,"ratio")
    plan=[tuple(map(pt,q)) for q in FAR_PLAN]
    total=ZERO
    for j,(x,d0) in enumerate(plan):
        final=j+1==len(plan)
        y=H1 if final else plan[j+1][0]
        tail=1/(n*m.b*SLOPE) if final else ZERO
        a=TR if final else NEAR
        total+=a*(y-x+tail)*decay(n*(d0*m.b-m.ell).lo)/m.step
    return upper(total)


def probabilities(m,n,threshold):
    """P(|h| >= threshold). Numerator and complementary mass are separate."""
    modes=gauge(m.b,G,n,D,cap=CAP2)
    left=m.weights(n,False)
    right=m.weights(n,True)
    huge=rest(m,n)
    total=I(sum(right))*NEAR+huge
    bad=modes["free"]*modes["bad"]*total
    obs=[]
    for event in (True,False):
        lower_mass=0
        upper_mass=0
        for j,(lo,hi) in enumerate(zip(left,right)):
            a=j*m.step.lo
            b=a+m.step.lo
            win=a-threshold.hi if event else threshold.lo-b
            lose=threshold.lo-b if event else a-threshold.hi
            if win>0:
                rate=I(win)*I(win)/(16*G*G*modes["base"])
                lower_mass+=lo*(S-decay(n*rate.lo).hi)//S
            if lose>0:
                rate=I(lose)*I(lose)/(16*G*G*modes["variance"])
                upper_mass+=-(-hi*decay(n*rate.lo).hi//S)
            else:
                upper_mass+=hi
        # Leaving h>=.16 in the central bin also needs a Gaussian escape.
        if event:
            rem=huge
        else:
            rate=(H0-threshold)*(H0-threshold)/(16*G*G*modes["variance"])
            rem=huge*decay(n*rate.lo)
        obs.append((I(lower_mass),upper(modes["factor"]*(I(upper_mass)*NEAR+rem)+bad)))
    (p,q),(r,s)=obs
    return I((p/(p+s)).lo,(q/(q+r)).hi)


def rounded(p,fail_small):
    return (p.lo*RES//S if fail_small else -(-p.hi*RES//S))


def best(k,targets,others):
    """Integer binomial tails. At least j successes for target states."""
    probs=[rounded(y,True) for y in targets]+[rounded(y,False) for y in others]
    scale=RES**k
    price=len(others)*scale
    masses=[(RES-p)**k for p in probs]
    current=(price,0)
    for j in range(k):
        price+=sum(masses[:len(targets)])-sum(masses[len(targets):])
        if price<current[0]:
            current=price,j+1
        masses=[(scale if j+1==k else 0) if x==RES else
                y*(k-j)*x//((j+1)*(RES-x)) for x,y in zip(probs,masses)]
    demand(masses==[x**k for x in probs] and current[1]>0,"binomial")
    return I(-(-current[0]*S//scale)),current[1]


def coarse(k,targets,others):
    a=min(p.lo for p in targets)
    b=max(p.hi for p in others)
    demand(a>b,"probability separation")
    gap=I(a-b)
    threshold=(a+b)*k//(2*S)+1
    fail=(len(targets)+len(others))*decay((k*gap*gap/2).lo)
    return upper(fail),threshold


def rule(lo,hi,k):
    method=coarse if k>3000 else best
    a,ia=method(k,[lo[1],lo[2]],[lo[0],lo[3]])
    b,ib=method(k,[hi[1]],[hi[2]])
    return ia,ib,a+b


def plan(mm,n,l,r,counts):
    l0,r0=pt(l),pt(r)
    demand(l0.lo>0 and l0.hi<r0.lo<H0.lo,"thresholds")
    a=[probabilities(m,n,l0) for m in mm]
    b=[probabilities(m,n,r0) for m in mm]
    for k in counts:
        ia,ib,f=rule(a,b,k)
        if f.hi<ALPHA.lo:
            return dict(n=n,cuts=[l,r],shots=k,minimum_counts=[ia,ib],failure=fmt(f.hi),
                        method="Hoeffding" if k>3000 else "binomial",
                        prob_low=[v.pair() for v in a],prob_high=[v.pair() for v in b])
    raise ArithmeticError(str([[round(float(z),4) for z in y.pair()] for y in a+b]))


PLANS=[
    (2000000,".04",".115",[25000,50000,80000,100000,150000,250000]),
    (2500000,".045",".112",[4500,6000,8000,10000]),
    (3000000,".05",".112",[800,1000,1200,1500,1800,2000]),
    (5000000,".055",".112",[140,160,180,200,220,250,300]),
    (7500000,".055",".112",[40,50,60,70,80,90,100]),
    (10000000,".06",".112",[25,30,35,40,45,50,60]),
    (15000000,".065",".112",list(range(8,25))),
    (20000000,".07",".112",list(range(4,15))),
    (25000000,".07",".112",list(range(3,12))),
    (30000000,".075",".112",list(range(2,10))),
]


def run():
    mm=meshes()
    regs=[far(m) for m in mm]
    rows=[]
    for vals in PLANS:
        item=plan(mm,*vals)
        print(item["n"],item["shots"],item["minimum_counts"],item["failure"][:9],flush=True)
        rows.append(item)
    code=(*RELATED,"crossing_roots_detect_count")
    return dict(**provenance(code,FILES),passed=True,delta=D.pair(),g=G.pair(),T=list(TEMPS),
                classes=["low","high","middle","low"],rows=rows,outer=regs,
                scope="Independent repetitions per thermal label at the listed exact N only. "
                      "Check the first count for a low label before using the second count.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
