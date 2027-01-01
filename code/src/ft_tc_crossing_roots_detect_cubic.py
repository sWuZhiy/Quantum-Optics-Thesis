"""Smaller pressure uncertainty via odd-in-displacement cancellation.

All energy fits are only trial curves. Signs follow from the scaled Schur
polynomial across entire intervals in h^2 with controlled PSD remainder.
"""
from pathlib import Path
import argparse
from copy import copy
from math import factorial

from ft_tc_crossing_roots_detect_static import (I,S,ZERO,ONE,D,G,K0,K,X,H0,H1,TR,FAR,
        N_MIN,MLOW,SLOPE,NEAR,FILES,OUT,HERE,PROOF,Static,outer,scaled,pt,fmt,power,
        demand,lower,upper,mid,mag,product,pm,load,write,provenance,dyn,prove,verified,box)
from ft_tc_crossing_roots_detect_pressure import proposed,expminus,encode,reference,ln
from ft_tc_crossing_roots_detect_joint import thermal_requirement,EDGES
from ft_tc_crossing_roots_detect_modes import gain,factor
from ft_tc_crossing_roots_gauge import PI

A_LOW=pt(".85")
A_HIGH=pt("1.15")
RAD=pt(".10")
CORE=pt(".02")
FREQ=pt(".0004")
SLACK=pt("1e-18")
NEAR2=1+pt("1e-26")


def third_factor(t):
    # exp(t u^3) at |u|<=1, compressed to a final u^22 interval.
    demand(K==21 and t.mag()<S,"cubic exponent")
    co=[ZERO]*(K+2)
    co[0]=ONE
    for j in range(1,8):
        co[3*j]=t*co[3*j-3]/j
    u=I(t.mag())
    co[K+1]=pm(power(u,8)*u.exp()/factorial(8))
    return co


def test(f,om,x,d,k,a,up):
    # d + k (y-x)^2 [1 + a (y-x)/x]
    d0=d+k*x*x*(1-a)
    c1=k*x*(3*a-2)
    c2=k*(1-3*a)
    c3=k*a/x
    g=copy(f)
    t=f.b*c3*X*X*X
    factors=[third_factor((j+1)*t) for j in range(9)]
    g.terms=[product(row,factors[i//3]) for i,row in enumerate(f.terms)]
    y=f.b*d0
    p=f.b*(c1-(om-1)*K0)*X
    q=f.b*c2*X*X
    u=I(y.mag()+p.mag()+q.mag()).exp()*dyn(f.b,X)
    v=I(t.mag()).exp()
    # The scalar geometric prefactor now has an extra exp(|t|).
    demand((u*v).hi<S and (v*(1-u)/(1-u*v)).hi<=2*S,"changed PSD radius")
    det,rem=g.poly(y,p,q)
    return det if up else [p-2*r for p,r in zip(det,rem)]


def certify(f,om,x0):
    slope,x,d,k=proposed(f,om,x0)
    demand(k.lo>0 and slope.lo>0 and x.lo>0 and om.lo>0 and
           (om*K0).lo>=MLOW.hi,"two wells")
    z=lower(x*CORE)
    w=lower(x*RAD)
    l,r=x-w,x+w
    p=slope*(1-pt("1e-8"))
    q=slope*(1+pt("1e-8"))
    low,high=d-SLACK,d+SLACK
    baseline=I(min(0,low.lo))
    top=lower(p*z*(1-3*CORE))
    core=lower(low+k*w*w*(1-A_HIGH*RAD))
    gap=lower(baseline+(I(min(top.lo,core.lo))-baseline)/2)
    demand(gap.lo>baseline.hi and gap.hi<FAR.lo,"barrier")
    lower_n=f.level(om,ZERO,p,-3*p/x)[0]
    upper_n=f.level(om,ZERO,q,ZERO)[1]
    bridge=f.level(om,gap,ZERO,ZERO)[0]
    checks=[prove(lower_n,ZERO,z,1),prove(upper_n,ZERO,z,-1),
            prove(test(f,om,x,low,k,A_HIGH,False),l,x,1),
            prove(test(f,om,x,low,k,A_LOW,False),x,r,1),
            prove(test(f,om,x,high,k,A_LOW,True),l,x,-1),
            prove(test(f,om,x,high,k,A_HIGH,True),x,r,-1),
            prove(bridge,z,l,1),prove(bridge,r,X,1)]
    return dict(x=x,z=z,w=w,energy=I(low.lo,high.hi),p=p,q=q,k=k,gap=gap,
                leaves=checks)


def gaussians(row,n,b):
    x,w,z,k,p,q=[row[a] for a in ("x","w","z","k","p","q")]
    v=n*b
    # Normal well. Compare the quartic exponent by e^t <= 1+t e^t.
    u=1-3*CORE
    nu=(1+9/(4*v*p*x*u*u*u.sqrt()))/p.sqrt()
    nl=(1-expminus(v*q*z))/q.sqrt()
    # Ordered well. Pair +y and -y before bounding the integral.
    t=v*k*x*x
    c=3/((1-RAD)*(1-RAD)*(1-RAD).sqrt()*8)
    r=1-A_HIGH*RAD
    a=1+c*RAD*RAD
    skew=(A_HIGH-A_LOW)/(2*(PI*t).sqrt())
    sl=(1-expminus(v*k*w*w)-skew)/(k*x).sqrt()
    su=(1+c/(2*t)+a*skew+3*A_HIGH/(8*t)
        +15*A_HIGH*A_HIGH*a/(16*t*r*r*r*r.sqrt()))/(k*x).sqrt()
    demand(nl.lo>0 and sl.lo>0 and sl.hi<su.hi and nl.hi<nu.hi,"well constants")
    return nl,nu,sl,su


def point(model,t,omega,x):
    f=Static(model,t,x)
    proof=outer(mid(t))
    out=certify(f,omega,x)
    return dict(T=t,omega=omega,outside=proof,well=out)


def subleading(record,n):
    t,omega,row=[record[k] for k in ("T","omega","well")]
    b=1/t
    demand(n>=10000 and t.hi-t.lo<scaled("1e-50") and
           2*power(pt(".9"),1024).hi<(NEAR2-1).lo,"normalization")
    d=row["energy"]
    demand(d.sign(),"branch ambiguity")
    ordered=d.hi<0
    field=(row["x"]+row["w"]).sqrt() if ordered else row["z"].sqrt()
    mode=factor(b,G,n,D,field,omega,FREQ)
    minimum=gain(b,G,n,D,field,omega)
    pref=omega.sqrt()/(1-(-omega*b).exp())
    nl,nu,sl,su=gaussians(row,n,b)
    main,top,other=(sl,su,nu) if ordered else (nl,nu,su)
    lead=d if ordered else ZERO
    # Remaining static integral after normalizing by exp(-N beta lead).
    rates=[-d if ordered else d,row["gap"]-lead,FAR-pt("1e-50")-lead]
    demand(min(x.lo for x in rates)>0 and (I(min(x.lo for x in rates[1:]))*n*b).lo>S,
           "tail decay")
    scale=2*(n*b/PI).sqrt()
    middle=scale*H0*expminus(n*b*rates[1])
    outer_mass=scale*TR*(H1-H0+1/(n*b*SLOPE))*expminus(n*b*rates[2])
    miss=(middle+other*expminus(n*b*rates[0]))*NEAR2+outer_mass
    low=main*minimum["factor"]
    c=mode["factor"]
    high=top*c*NEAR2+miss*mode["free"]
    free_bad=mode["free"]*mode["bad"]
    high+=free_bad*(top*NEAR2+miss)
    l,r=ln(pref*low),ln(pref*high)
    demand(l.hi<r.lo,"constant ratio")
    return dict(ordered=ordered,price=-b*lead,constants=I(l.lo,r.hi),
                low=low,modes=mode,gain=minimum,miss=miss*mode["free"]/low+free_bad,
                static_upper=top,outer=outer_mass,middle=middle)


def optical(record,n,sub,target):
    t=record["T"]
    b=1/t
    a=record["well"]
    x,k,p=a["x"],a["k"],a["p"]
    if sub["ordered"]:
        edge=pt(".033")*x
        demand(edge.hi<=a["w"].lo,"inner core")
        margin=min(((x-edge).sqrt()-(target*pt(".96")/K0).sqrt()).lo,
                   ((target*pt("1.05")/K0).sqrt()-(x+edge).sqrt()).lo)
        g=k*(1-A_HIGH*RAD)
        outside=expminus(n*b*g*edge*edge)/(g*(x-a["w"])).sqrt()
    else:
        edge=pt(".008")*x
        demand(edge.hi<=a["z"].lo,"normal subdomain")
        margin=((target*pt(".01")/K0).sqrt()-edge.sqrt()).lo
        g=p*(1-3*CORE)
        outside=expminus(n*b*g*edge)/g.sqrt()
    demand(margin>0,"readout margin")
    mode=sub["modes"]
    noise=expminus(n*I(margin)*I(margin)/(16*G*G*mode["variance"]))
    defect=mode["factor"]*NEAR2*(outside+noise*sub["static_upper"])/sub["low"]
    return upper(sub["miss"]+defect)


def prepare(model,edge,design):
    t,tau,z,v=map(pt,design)
    d=1 if edge=="entry" else -1
    doc=verified(HERE/"roots.json")["bands"][0]["sections"][1][edge]
    target=box(doc["T"])
    p=box(doc["P"])
    q=d*box(doc["Q"])
    tasks=[]
    for j,k in ((0,0),(-1,0),(1,0),(0,-1),(0,1)):
        group=[]
        for s in (-1,1):
            a=t+s*tau
            b=1/a
            temp=a if not j else 1/(b-s*j*z)
            group.append(point(model,temp,1-s*d*k*v/b,mid(p/K0)))
        tasks.append(group)
    demand((t-target).mag()<tau.lo and q.lo>0,"temperature bracket")
    return dict(edge=edge,t=t,tau=tau,p=p,q=q,z=z,v=v,tasks=tasks)


def pair_bounds(data,n):
    tasks=data["tasks"]
    report=[[subleading(r,n) for r in pair] for pair in tasks]
    expected=(False,True) if data["edge"]=="entry" else (True,False)
    demand(all(tuple(v["ordered"] for v in pair)==expected for pair in report),"well swap")
    def secant(j):
        q=ZERO
        c=ZERO
        for k in range(2):
            v,u=report[j][k],report[0][k]
            q+=v["price"]-u["price"]
            c+=v["constants"]-u["constants"]
            if j<=2:
                q+=reference(1/tasks[j][k]["T"])[0]-reference(1/tasks[0][k]["T"])[0]
        return q+I(0,max(c.hi,0))/n
    bg=thermal_requirement(data)["bg"]
    z,v=data["z"],data["v"]
    energy=I((-secant(1)/z-bg).lo,(secant(2)/z-bg).hi)
    occupation=I((-secant(3)/v).lo,(secant(4)/v).hi)
    p,q=data["p"],data["q"]
    ex=[lower(energy-q*19/20),lower(q*21/20-energy)]
    signal=[optical(r,n,s,p) for r,s in zip(tasks[0],report[0])]
    return dict(n=n,reports=report,energy=energy,occupation=occupation,
                heat_ratio=energy/q,photon_ratio=occupation/p,excess=ex,signal=signal)


DESIGN={"entry":(".20693215171621","2.5e-6","1.16e-5","6e-8"),
        "exit":(".20954827486396","7e-7","3.2e-6","1.8e-8")}


def accepted(data,n):
    rec=pair_bounds(data,n)
    guard=1/(n*ONE)
    p=data["p"]
    demand(min(e.lo for e in rec["excess"])>0 and
           rec["occupation"].lo-guard.hi>(p*19/20).hi and
           rec["occupation"].hi+guard.hi<(p*21/20).lo,"joint means")
    return rec


def trial(data,record,m):
    n=record["n"]
    risks=[expminus(n*m*data["z"]*e) for e in record["excess"]]
    return dict(n=n,m=m,risks=risks,combined=upper(sum(record["signal"])+sum(risks)))


def run():
    model=load(HERE/"nodes.json.gz")
    old=verified(OUT/"joint.json")
    demand(old["passed"],"unrefined reference")
    choices=[(2048,160000000000),(256,200000000000),(64,350000000000),
             (16,1000000000000),(4,3500000000000),(1,14000000000000)]
    revised=[]
    like=[]
    for key in EDGES:
        d=prepare(model,key,EDGES[key])
        options=([28000000000,35000000000,45000000000,55000000000] if key=="entry" else
                 [450000000000,500000000000,600000000000,700000000000])
        for n in options:
            w=pair_bounds(d,n)
            if (min(x.lo for x in w["excess"])>0 and w["photon_ratio"].lo>scaled(".951")
                    and w["photon_ratio"].hi<scaled("1.049")):
                like.append(dict(**d,mean=accepted(d,n)))
                print(key,"same",n,flush=True)
                break
        demand(len(like)==len(revised)+1,"matched design")
        e=prepare(model,key,DESIGN[key])
        heat=thermal_requirement(e)
        mean=accepted(e,16000000000 if key=="entry" else 160000000000)
        rows=[]
        for repeats,n in choices:
            report=accepted(e,n)
            rows.append(dict(result=trial(e,report,repeats),mean=report))
        print(key,"new",mean["n"],heat["lower_total"],flush=True)
        revised.append(dict(**e,mean=mean,necessary=heat,examples=rows))
    joint=[]
    for a,b in zip(*[r["examples"] for r in revised],strict=True):
        x=a["result"]
        y=b["result"]
        q=upper(x["combined"]+y["combined"])
        print(x["n"],x["m"],q.pair()[1][:10],flush=True)
        demand(q.hi<scaled(".05"),"joint risk")
        joint.append(dict(n=x["n"],m=x["m"],risk=q))
    code=(*PROOF,"crossing_roots_detect_pressure","crossing_roots_detect_joint",
          "crossing_roots_detect_cubic","crossing_roots_response","crossing_scaling_response",
          "crossing_roots_detect_modes")
    return dict(**provenance(code,[*FILES,OUT/"joint.json"]),passed=True,
                delta=D.pair(),g=G.pair(),same=encode(like),sides=encode(revised),
                joint=encode(joint),
                scope="Same temperatures as joint.json and a second design with different "
                      "thermal offsets. Means and independent paired-energy measurements.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
