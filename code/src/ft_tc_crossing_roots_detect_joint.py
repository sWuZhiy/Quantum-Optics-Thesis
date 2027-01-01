"""Energy and optical readout at both first-order crossings of a fixed system."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_detect_pressure import (HERE,OUT,S,I,ZERO,ONE,pt,mid,scaled,
        demand,fmt,power,D,G,K0,PROOF,FILES,outer,Static,lower,upper,gauge,PI,load,
        write,provenance,ln,reference,expminus,chamber,encode,bound,verified,box)

EDGES={"entry":(".20693215171621","1e-6","1.4e-5","2.7e-8"),
       "exit":(".20954827486396","2.5e-7","4e-6","6.5e-9")}


def design(edge,model):
    source=verified(HERE/"roots.json")["bands"][0]["sections"][1]
    data=source[edge]
    t,tau,z,v=map(pt,EDGES[edge])
    p=box(data["P"])
    q=box(data["Q"])
    d=1 if edge=="entry" else -1
    q=d*q
    demand(q.lo>0 and (box(data["T"])-t).mag()<tau.lo,"order")
    modes={"center":(0,0),"cold_shift":(-1,0),"hot_shift":(1,0),
           "frequency_minus":(0,-1),"frequency_plus":(0,1)}
    tasks={}
    for key,(j,k) in modes.items():
        rows=[]
        for s in (-1,1):
            a=t+tau*s
            b=1/a
            temp=a if j==0 else 1/(b-s*j*z)
            omega=ONE-k*s*d*v/b
            rows.append(chamber(model,temp,omega,mid(p/K0),edge))
        tasks[key]=rows
    return dict(edge=edge,target=box(data["T"]),t=t,tau=tau,p=p,q=q,z=z,v=v,tasks=tasks)


def thermal_input(doc):
    t,tau=doc["t"],doc["tau"]
    b1,b2=1/(t-tau),1/(t+tau)
    (_,u),(_,v)=reference(b1),reference(b2)
    return b1-b2,v-u


def pair(doc,n):
    """The population intervals and the paired-energy Chernoff margins."""
    tasks=doc["tasks"]
    costs={key:bound(rows,n) for key,rows in tasks.items()}
    orient=[False,True] if doc["edge"]=="entry" else [True,False]
    demand(all([x["ordered"] for x in rows]==orient for rows in costs.values()),"branch")
    db,bg=thermal_input(doc)
    def delta(key):
        c=ZERO
        k=ZERO
        for j,row in enumerate(costs[key]):
            a=costs["center"][j]
            c+=row["price"]-a["price"]
            if key in ("cold_shift","hot_shift"):
                c+=reference(1/tasks[key][j]["T"])[0]-reference(1/tasks["center"][j]["T"])[0]
            k+=row["const"]-a["const"]
        return c+I(0,max(0,k.hi))/n
    z,v=doc["z"],doc["v"]
    u=I((-delta("cold_shift")/z-bg).lo,(delta("hot_shift")/z-bg).hi)
    light=I((-delta("frequency_minus")/v).lo,(delta("frequency_plus")/v).hi)
    p,q=doc["p"],doc["q"]
    excess=[lower(u-q*19/20),lower(q*21/20-u)]
    return dict(n=n,energy=u,energy_ratio=u/q,occupation=light,occupation_ratio=light/p,
                cost=costs,margin=excess,bg=bg,db=db)



def optical(doc,report):
    """One quadrature reading per state, independent of the calorimetric sample."""
    n=report["n"]
    target=doc["p"]
    labels=[]
    for row,record in zip(doc["tasks"]["center"],report["cost"]["center"]):
        env=row["well"]
        x,w,_,_=env["ordered"]
        if record["ordered"]:
            r=min(((x-w).sqrt()-(target*pt(".96")/K0).sqrt()).lo,
                  ((target*pt("1.05")/K0).sqrt()-(x+w).sqrt()).lo)
        else:
            r=((target*pt(".01")/K0).sqrt()-env["normal"][0].sqrt()).lo
        demand(r>0,"optical margin")
        cap=expminus(n*I(r)*I(r)/(16*G*G*record["var"]))
        labels.append(dict(radius=I(r),failure=upper(record["leak"]+record["factor"]*cap)))
    return labels


def thermal_requirement(doc):
    db,bg=thermal_input(doc)
    exponent=db*(bg+doc["q"]*21/20)
    demand((bg+doc["q"]*19/20).lo>0 and db.lo>0,"signed energy signal")
    total=ln(pt("19"))/exponent
    return dict(db=db,bg=bg,log_odds=exponent,lower_total=-(-total.lo//S))


def certify(doc,n,repeats):
    report=pair(doc,n)
    q=doc["q"]
    p=doc["p"]
    for f,width,guard in [(report["energy"],q,ZERO),
                           (report["occupation"],p,1/(n*ONE))]:
        demand(f.lo-guard.hi>=(19*width/20).hi and f.hi+guard.hi<=(21*width/20).lo,
               "mean "+doc["edge"]+" n="+str(n)+" "+str((f/width).pair()))
    optics=optical(doc,report)
    odds=[expminus(n*repeats*doc["z"]*e) for e in report["margin"]]
    return dict(**report,repeats=repeats,optical=optics,energy_risk=odds,
                total=upper(sum(odds)+sum(a["failure"] for a in optics)))


def run():
    model=load(HERE/"nodes.json.gz")
    examples=[(1,14000000000000),(4,4300000000000),(16,1900000000000),
              (64,1300000000000),(256,1120000000000)]
    sides=[]
    for name in EDGES:
        item=design(name,model)
        heat=thermal_requirement(item)
        n0=70000000000 if name=="entry" else 1070000000000
        thermal=certify(item,n0,1)
        rows=[certify(item,n,m) for m,n in examples]
        print(name,n0,heat["lower_total"],flush=True)
        sides.append(dict(**item,necessary=heat,mean=thermal,examples=rows))
    totals=[]
    for a,b in zip(*[d["examples"] for d in sides],strict=True):
        risk=upper(a["total"]+b["total"])
        print(a["n"],a["repeats"],risk.pair()[1][:10],flush=True)
        demand(risk.hi<scaled(".05"),"joint confidence")
        totals.append(dict(n=a["n"],repeats=a["repeats"],failure=risk))
    code=(*PROOF,"crossing_roots_detect_pressure","crossing_roots_detect_joint")
    return dict(**provenance(code,FILES),passed=True,delta=D.pair(),g=G.pair(),
                sides=encode(sides),joint=encode(totals),
                scope="Both first-order crossings. Each of four temperatures uses "
                      "one quadrature reading and a separate ensemble of energy "
                      "measurements. Energy is hot minus cold on both crossings. "
                      "The individual mean rows certify populations only.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
