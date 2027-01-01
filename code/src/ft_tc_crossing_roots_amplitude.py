"""Exclude a second ordered equilibrium magnitude inside the reentrant windows."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_fold import (ALL_G,ALL_Z,BETA,FIELD,BASE,D,Fold,G,K0,MU,
        dnorm,contour,load,make_tables,minimizer)
from ft_tc_crossing_roots_continuous import (T,D as DC,X,GBAND,K,Local,DEG)
from ft_tc_crossing_roots_schur import (I,S,ONE,ZERO,pt,mid,fmt,scaled,demand,
                                        power,dyn,diff,power_eval)
from ft_tc_global import P
from ft_tc_global_report import write
from ft_tc_scale_field import provenance
from ft_tc_upper_join import box,verified

ETA=I(S-scaled("1e-7"),S)


def first(fold):
    model=load(BASE/"nodes.json.gz")
    tables=make_tables()
    foo=Fold(tables,model,ALL_G,pt(".02"),pt(".022"))
    q,_,_=minimizer(foo,ZERO)
    demand(box(fold["convexity"]["dz"]).lo>0,"increasing with Delta")
    x2=min(box(row["Fxx"]).lo for row in fold["convexity"]["Hessian"])
    d=I(scaled(".04"),scaled(".040004"))
    v=(-d*BETA).exp()
    w=(-(d+pt(".8"))*BETA/2).exp()
    disc=((1-v)*(1-v)+4*w*w).sqrt()
    gap=2*disc/(1+v+disc)
    k=1/(16*ALL_G*ALL_G)
    rows=[]
    for i in range(10):
        x=pt(".002")*i
        y=x+pt(".002")
        l=(BETA*x*k).exp()
        z=dyn(I(BETA.hi),y)
        tr=2-(2-gap)/l-2*z/(l*(l-z))
        demand(tr.lo>0 and z.hi<l.lo,"trace")
        rows.append(dict(x=I(x.lo,y.hi).pair(),lower=fmt(tr.lo)))
    low=I(min(scaled(row["lower"]) for row in rows))
    eps=I(FIELD.hi)*I(q.mag())/low
    radius=pt(".07")
    l=(BETA*radius*k).exp()
    z=dyn(I(BETA.hi),radius)*l
    a=l/(1-z)
    mass=4*(1+a)*a/(1-z)
    lost=2*mass*eps/(radius*radius*radius)
    demand(z.hi<S and 3*FIELD.hi<=radius.lo and lost.hi<x2,"shifted curvature")
    return dict(traces=rows,minimum=q.pair(),epsilon=eps.pair(),radius=radius.pair(),
                derivative_majorant=mass.pair(),loss=lost.pair(),Fxx=fmt(x2),
                margin=fmt(x2-lost.hi))


def finite_majorant(beta):
    r=pt(".06")
    l=(beta*K*r).exp()
    z=dyn(beta,r)*l
    a=1+sum(l*power(z,j) for j in range(4))
    # The tail starts at x^10. Control D''/x.
    demand(DEG==10 and 11*X.hi<=9*r.lo,"coefficient ratio")
    return 90*power(X,7)*2*a*a/power(r,10)


def late_majorant(beta,rows):
    r=2*X
    l=(beta*K*r).exp()
    q=dyn(beta,r)*l
    m=[[p.interval(I(2*S)) for p in rows[3*i:3*i+3]] for i in range(4)]
    e=[]
    for j in range(3):
        u=I((int(j!=1)-ETA*m[0][j]).mag())+(l-1)*m[0][j]
        e.append(u+sum(power(l,i+1)*m[i][j] for i in range(1,4)))
    demand(q.hi<S and 5*X.hi<=3*r.lo,"late powers")
    v=power(l,4)*q/(1-q)
    a,c=v*m[3][0],v*m[3][2]
    demand(min(a.lo,c.lo)>0,"moment III")
    mass=e[0]*c+e[2]*a+2*e[1]*(a*c).sqrt()+2*a*c
    return 12*X*mass/power(r,4)


def second_bounds(local,t):
    beta=t.inv()
    p=local.ingredients(beta,DC)
    # Only exact-order enclosures through degree 9 are extracted.
    z=beta*K*X
    terms=[ETA]
    for j in range(1,DEG):
        terms.append(-terms[-1]*z/j)
    q=P(terms+[ZERO])
    def entry(j):
        v=int(j!=1)
        h=q
        for i in range(4):
            v=v-h*p[3*i+j]
            h=h*q
        return v
    a,b,c=map(entry,(0,1,2))
    det=(a*c-b*b).t[:DEG]
    deriv=diff(diff(det))
    c2=deriv[0]/(X*X)
    rest=power_eval(deriv[1:],I(0,S))/(X*X*X)
    low=late_majorant(beta,p)
    high=finite_majorant(beta)
    return dict(Dxx0=c2,rest=rest,tail=low,field=high,slope=rest-low-high)


def second(doc):
    local=Local()
    maxdiff=box(doc["heights"][0])
    beta=T.inv()
    terms=[min(scaled(row["lower"][i]) for row in doc["small"]) for i in range(4)]
    w,shift,tr,det=[I(v) for v in terms]
    e=4*pt("2.65")*pt("2.65")*beta*maxdiff*X/(w*shift*shift*tr)
    demand(e.hi<=S-ETA.lo and min(terms)>0,"continuous eta")
    def visit(t,depth=0):
        v=second_bounds(local,t)
        if v["Dxx0"].lo>0 and v["slope"].lo>0:
            return [dict(T=t.pair(),**{k:z.pair() for k,z in v.items()})]
        demand(depth<15,"continuous curvature "+str(t.pair()))
        x=mid(t).lo
        return visit(I(t.lo,x),depth+1)+visit(I(x,t.hi),depth+1)
    return dict(eta=ETA.pair(),epsilon=e.pair(),cells=visit(T))


def run():
    paths=[BASE/"fold.json",BASE/"continuous.json"]
    fold,continuous=map(verified,paths)
    demand(fold["passed"] and continuous["passed"],"fold certificates")
    code=("crossing_roots_amplitude","crossing_roots_fold","crossing_roots_continuous",
          "crossing_roots_schur","crossing_roots_warm","crossing_roots_cold",
          "crossing_roots","global","enclosure","upper_join","global_report","scale_field")
    return dict(**provenance(code,paths),passed=True,first=first(fold),second=second(continuous),
                scope="Unique equilibrium magnitude in the ordered portions of the two windows. "
                      "Symmetry-related signs are not distinguished.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
