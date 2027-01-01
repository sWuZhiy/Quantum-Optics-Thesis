"""Global positive derivative at a slightly detuned coupling.

Prove h^2-monotonicity away from zero using Fredholm determinants and
their derivatives under a moving trace threshold. Interval endpoints
for the elementary traces suffice by their field and beta monotonicity.
"""
import argparse
from math import comb,factorial
from pathlib import Path

from ft_tc_crossing_fredholm import (
    Fredholm,I,S,ZERO,ONE,pt,mid,pm,scaled,power,upper,lower,fmt,demand,
    series,diff,conv,exp,taylor_exp,inputs,SOURCES,
)
from ft_tc_crossing_readout import (
    CODE,Domain,REGION,CHART,FOLD,constants,write,provenance,
)

FILES=tuple(dict.fromkeys((*SOURCES,*CODE,"crossing_monotone")))
END=pt(".54")
START=pt(".0007")
MAXEPS=pt("1e-10")
RHOLO=pt(".3")
RHOHI=pt("1.0")
THI=pt("3.2")


def positive(a,x,depth=0):
    p=series(a,x)
    if p.lo>0:return p.lo,1
    if depth>=34 or p.hi<=0:
        raise ArithmeticError((depth,x.pair(),p.pair()))
    w=mid(x)
    u,i=positive(a,I(x.lo,w.lo),depth+1)
    v,j=positive(a,I(w.lo,x.hi),depth+1)
    return min(u,v),i+j


def ordered(folder,temp,d):
    cold=Fredholm(folder,fmt(d.hi),fmt(temp.lo),jets=0)
    hot=Fredholm(folder,fmt(d.lo),fmt(temp.hi),jets=0)
    b=temp.inv()
    lo,hi=hot.lam,cold.lam
    L=I(lo.lo,hi.hi)
    e=[]
    for j in range(9):
        rows=[]
        u=power(lo/L,j)
        v=power(hi/L,j)
        for l,h in zip(hot.e[j][0],cold.e[j][0],strict=True):
            rows.append(I((l*u).lo,(h*v).hi))
        e.append(rows)
    return b,e


def fields(e,b,X=END):
    # Upper bound for the first omitted x^k coefficient times the
    # complete geometric remainder, separately for its derivative.
    p,q=[],[]
    for j,row in enumerate(e):
        k=len(row)
        u=upper(b*j/2)
        r=u*u*X/((2*k+1)*(2*k+2))
        demand(r.hi<S,"minor tail")
        lead=upper((1<<j)*power(u,2*k)/(factorial(j)*factorial(2*k)))
        p.append(row+[I(0,(lead/(1-r)).hi)])
        q.append(diff(row)+[I(0,(lead*(k+r/(1-r))/(1-r)).hi)])
    # Each nine-path minor contains at least seven nonconstant paths.
    dyn=[ZERO,*p[1][1:]]
    v=conv(p[8],dyn,200)
    w=conv(q[8],dyn,200)
    y=conv(p[8],q[1],200)
    demand(len(w)==len(y),"degree")
    p.append([I(0,(a/7).hi) for a in v])
    q.append([I(0,((a+c)/7).hi) for a,c in zip(w,y)])
    return p,q


def test_outer(b,e,m,a=START,X=END,gamma=pt("1.05")):
    """cubic upper offset for exp(beta D(x)), strict slope below it."""
    p,q=fields(e,b,X)
    top=ONE+gamma*power(X,3)
    price=m*b
    budget=upper(series(p[1],X)*top)
    demand(budget.hi<8*S and (16*m*m*X).lo>S,"alternating tail / norm")
    K=9
    diag=[ZERO]*160
    slope=[[ZERO]*160 for _ in range(K+1)]
    for j in range(K+1):
        u=(K-j)*price
        expo=taylor_exp(u,48)
        demand((u*X).hi<50*S,"exponential remainder")
        expo.append(I(0,(expo[-1]*u/49/(1-u*X/50)).hi))
        v=conv(expo,p[j],159)
        w=conv(expo,q[j],159)
        demand(len(v)==len(expo)+len(p[j])-1 and len(w)+1==len(v),"degrees")
        w.append(ZERO)
        sign=(-1)**j
        for k in range(j+1):
            shift=3*k
            fac=power(gamma,k)*comb(j,k)*sign
            demand(shift+len(v)<=len(diag),"degree")
            for l,t in enumerate(v):
                diag[l+shift]+=fac*t
                slope[k][l+shift]+=fac*(w[l]-j*price*t)
    # diag at x=0 vanishes identically for all allowed beta,d.
    demand(diag[0].lo<=0<=diag[0].hi,"zero field")
    diag[0]=ZERO
    box=I(a.lo,X.hi)
    below,parts=positive([-t for t in diag],box)
    envelope=[]
    for i in range(K+1):
        bern=[ZERO]*160
        for k in range(i+1):
            v=ONE*comb(i,k)/comb(K,k)
            bern=[y+v*t for y,t in zip(bern,slope[k])]
        margin,count=positive(bern,box)
        envelope.append([fmt(margin),count])
    return dict(beta=b.pair(),x=box.pair(),gamma=gamma.pair(),
                tail=budget.pair(),cap=[fmt(below),parts],bernstein=envelope)


def near(data):
    a,c,f,k,r,q=constants(data)
    m=data.constants["alpha"]
    sign=RHOLO*data.t/k
    t=I(0,THI.hi)
    temp=data.t-I(0,(t*r*MAXEPS).hi)
    section=data.station(temp,data.d)
    ab=-section.val(t=2)/2
    fb=-section.val(j=1,t=1)
    cut=pt(".000005")
    cb=-section.val(I(0,cut.hi),j=2)/2
    wide=-section.val(I(0,START.hi),j=2)/2
    h=ab-fb*fb/(3*cb)
    outer=3*wide*cut-2*fb*THI*r*MAXEPS
    demand(ab.lo>0 and outer.lo>0,"positive growth at intermediate x")
    # D_x/epsilon^2 >= rho*T*/k + (B/2-F_T^2/(3C)) r^2 t^2.
    margin=sign+h*power(r*t,2)
    demand(fb.lo>0 and cb.lo>0 and margin.lo>0,"small-field monotonicity")
    costs=m+I(0,(RHOHI*data.t/k*power(MAXEPS,2)).hi)
    return temp,costs,dict(a=ab.pair(),f=fb.pair(),C=cb.pair(),margin=margin.pair(),
                           intermediate=outer.pair(),Cwide=wide.pair(),field_cut=cut.pair())


def run(folder):
    data=Domain()
    paths=[REGION,CHART,FOLD,*inputs(folder,"weak",8)]
    key=provenance(FILES,paths)
    temp,m,inner=near(data)
    b,e=ordered(folder,temp,data.d)
    outer=test_outer(b,e,m)
    print(inner["margin"],outer["cap"],flush=True)
    return dict(**key,passed=True,temp=temp.pair(),cost=m.pair(),
               rho=[fmt(RHOLO.lo),fmt(RHOHI.hi)],t_max=fmt(THI.hi),
               eps=fmt(MAXEPS.hi),inner=inner,outer=outer,
               scope="D_x>0 at every x>=0, for the specified detuning and temperatures.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
