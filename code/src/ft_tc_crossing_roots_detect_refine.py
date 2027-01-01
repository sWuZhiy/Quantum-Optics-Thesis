"""Refine the common thermal decoder using the restricted dynamic factors."""
import argparse
from pathlib import Path
from ft_tc_crossing_roots_detect_reverse import (
    DEPS,TEMPS,H0,NEAR,PROOF,FILES,OUT,HERE,S,I,D,G,ZERO,ONE,pt,scaled,fmt,power,
    upper,lower,provenance,Distribution,load,encode,write,demand,decay)
from ft_tc_crossing_roots_detect_count import rule
from ft_tc_crossing_roots_detect import CUTS,ALPHA
from ft_tc_crossing_roots import verified,box
from ft_tc_crossing_roots_detect_pressure import ln,expminus


def data():
    model=load(HERE/"nodes.json.gz")
    return [Distribution(model,pt(t),1600) for t in TEMPS]


def submass(job,a,b,base):
    m=job.grid
    variance=job.estimate["kubo"]["base"]
    c=job.low*(base/variance).sqrt()
    total=NEAR*I(sum(m.weights(a,True)))
    tail=job.far(a)
    gain=(c/(job.high*total+job.free*tail+job.bad*(total+tail))).lo
    return [gain*v//S for v in m.weights(b,False)]


def common_loss(jobs,a,b):
    demand(a>=1000000,"lower gauge scale")
    base=I(min(j.estimate["kubo"]["base"].lo for j in jobs))
    measures=[submass(job,a,b,base) for job in jobs]
    loss=sum(p+q+r+s-max(p+s,q,r) for p,q,r,s in zip(*measures))
    return I(loss)


def shotsingle(job,index,n):
    m=job.grid
    l,r=[scaled(v) for v in CUTS]
    rates=[]
    for j,y in enumerate(m.values):
        a,b=j*m.step.lo,(j+1)*m.step.lo
        d=l-b if index in (0,3) else a-r if index==1 else min(a-l,r-b)
        h=I(max(0,d))
        rates.append(y.lo+(h*h/job.var).lo)
    charge=min(min(rates),min((job.b*q["D"]-m.ell).lo for q in job.estimate["tail"]))
    good=I(sum(p for i,p in enumerate(m.weights(n,False)) if m.values[i].hi<=charge))
    bad=I(sum(decay(n*q).hi for q in rates))
    value=job.bad+(job.high*NEAR*bad+job.free*job.far(n))/(job.full*good)
    return upper(value)


def many(jobs,n,lo,hi,steps):
    a=[job.probability(n,n,pt(lo)) for job in jobs]
    b=[job.probability(n,n,pt(hi)) for job in jobs]
    for m in steps:
        k,u,fail=rule(a,b,m)
        if fail.hi<=ALPHA.lo:
            return dict(n=n,threshold=[lo,hi],shots=m,counts=[k,u],failure=upper(fail),p=a,q=b)
    raise ArithmeticError("count certificate "+str(n))


def crossing_order(row,m,h):
    a,b=[box(x) for x in (row["cold"],row["hot"])]
    p,q=(a,b) if h<0 else (b,a)
    p=lower(p)
    q=upper(q)
    demand(p.lo>q.hi and p.hi<S and q.lo>0,"threshold ordering")
    return upper(power((p*q).sqrt()+((1-p)*(1-q)).sqrt(),2*m))


def ranked(jobs,n):
    # One common threshold below the thermodynamic ordered amplitude.
    h=pt(".123")
    p=[u.probability(n,n,h) for u in jobs]
    def kl(a,y):
        return lower(a*ln(a/y)+(1-a)*ln((1-a)/(1-y)))
    intervals=[]
    for hi,lo in zip(p,p[1:]):
        x,y=lower(hi),upper(lo)
        t=I((x.lo+y.hi)//2)
        demand(0<y.lo<t.lo<x.lo<S,"ordering")
        intervals.append((kl(t,x),kl(t,y),t))
    for k in (100,150,200,250,300,400,500,750,1000,1250,1500,2000,2500,3000,
              4000,5000,6000,7500,10000,15000,20000,25000,40000):
        risk=sum(expminus(k*v) for x,y,_ in intervals for v in [x,y])
        if risk.hi<ALPHA.lo:
            thresholds=[t.lo*k//S+1 for _,_,t in intervals]
            demand(all(x>y for x,y in zip(thresholds,thresholds[1:])),"frequency order")
            return dict(n=n,prob=p,m=k,frequency=intervals,risk=risk,counts=thresholds,
                        threshold=h)
    raise ArithmeticError("repeat rank "+str(n))


def extension(jobs,i,j):
    p=common_loss(jobs,i,j)
    if power(1-p/4,4).hi<(1-ALPHA).lo:
        return [dict(first=i,last=j,loss=p)]
    demand(i<j,"nonexcluded")
    k=(i+j)//2
    return extension(jobs,i,k)+extension(jobs,k+1,j)


PROPOSALS=[
 (1500000,".035",".112",[12000,20000,30000,50000]),
 (2000000,".04",".115",[900,1200,1400,1800,2000,2400,2800]),
 (2500000,".045",".112",[400,500,600,700,800,1000]),
 (3000000,".05",".112",[200,250,300,350,400,500]),
 (5000000,".055",".112",[70,80,90,100,110,120,140,160]),
 (7500000,".055",".112",[25,30,35,40,45,50,60]),
 (10000000,".06",".112",[15,18,20,22,25,28,30,35,40]),
 (15000000,".065",".112",list(range(7,22))),
 (20000000,".07",".112",list(range(4,15))),
 (25000000,".07",".112",list(range(3,12))),
]


def run():
    base=verified(OUT/"one.json")
    inv=verified(OUT/"reverse.json")
    jobs=data()
    a=base["necessary"][-1]["last"]+1
    rows=extension(jobs,a,38750000)
    n=44600000
    err=[shotsingle(job,i,n) for i,job in enumerate(jobs)]
    demand(sum(err).hi<ALPHA.lo,"upper extension")
    print("size",len(rows),n,sum(err).pair()[1][:10],flush=True)
    ranks=[ranked(jobs,n) for n in [1000000,1500000,2000000,3000000,4000000,5000000]]
    print("ranks",[(v["n"],v["m"]) for v in ranks],flush=True)
    counts=[]
    for p in PROPOSALS:
        y=many(jobs,*p)
        counts.append(y)
        print("repeat",y["n"],y["shots"],y["failure"].pair()[1][:10],flush=True)
    data0=inv["samples"][1]
    lo,_,hi=data0["tests"]
    m=2000
    prob=crossing_order(lo,m,1)+crossing_order(hi,m,-1)
    demand(data0["n"]==3000000 and prob.hi<ALPHA.lo,"direction test")
    ps=[*FILES,OUT/"one.json",OUT/"reverse.json"]
    code=(*DEPS,"crossing_roots_detect_count","crossing_roots_detect_refine")
    return dict(**provenance(code,ps),passed=True,delta=D.pair(),g=G.pair(),
                T=list(TEMPS),modes=encode([v.estimate for v in jobs]),
                necessary=encode(rows),sufficient=encode(dict(n=n,risks=err,cuts=list(CUTS))),
                ranked=encode(ranks),repeated=encode(counts),
                order=encode(dict(n=data0["n"],m=m,risk=prob)),
                scope="Common single-quadrature classifier. Rank decoding uses an explicit "
                      "size and temperature calibration and reports the four labels by name. "
                      "Repeated protocols apply at the listed exact sizes only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
