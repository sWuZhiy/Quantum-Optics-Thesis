"""Fixed-g tests on both sides of the tricritical turning point."""
import argparse
from fractions import Fraction as Rat
from pathlib import Path

from ft_tc_enclosure import I,S,ONE,scaled,fmt
from ft_tc_global import P
from ft_tc_rectangle import transform
from ft_tc_scaleup_field_fold import alpha,pt,certify,provenance,write,demand
from ft_tc_scaleup_field_witness_nodes import T0,T1,D,G,MID,HALF,N,CODE
from ft_tc_upper_bounds import cos_lower,enclose,tail
from ft_tc_upper_join import verified

X=pt(".54")
ERR=scaled("1e-9")
R=32
MAJOR=10**13


def budget():
    # Complex beta ellipse. Normalize by lambda_+(beta) after extracting
    # the all-down energy.  Its real part is greater than 1/2.
    radius=HALF*enclose((Rat(R)+Rat(1,R))/2)
    lo,hi=MID-radius,MID+radius
    p=radius*D/((lo*D).exp()-1)
    q=radius*(D+pt(".8"))
    demand(lo.lo>0 and cos_lower(2*p).lo>0 and cos_lower(q).lo>0 and
           p.hi<scaled(".7") and q.hi<scaled("1.4"),"complex normalization")
    w=pt("2.65")
    r=pt(".6")
    y=hi*r.sqrt()/2
    m=(y.exp()+(-y).exp())/2-1
    b2,v=16*m,4*m
    cost=1/(16*G*G)
    L=(hi*cost*r).exp()
    theta=pt("1.75")*r
    W=2*w*L+w*w*r+v*v/r
    C=(L+theta)*(L+theta)*(L+4)+(L+2*theta)*b2+v*b2
    M=W*C+2*w*b2*(v+theta)*(v+theta)
    err=enclose(tail(N,Rat(R),MAJOR))
    vals=dict(radius=radius,phase_v=2*p,phase_w=q,W=W,shift=L+theta,trace=2*M,det=M*M/r,
              alias=err)
    demand(max(v.hi for v in vals.values())<MAJOR*S and err.hi<ERR and
           X.hi<r.lo and 16*X.lo*cost.lo*cost.lo>S**3,"analytic budget")
    return {k:v.pair() for k,v in vals.items()}


class Witness:
    def __init__(self,path):
        self.limits=budget()
        data=verified(path)
        demand(data["passed"] and len(data["rows"])==N and data["g"]==G.pair()
               and data["delta"]==D.pair() and data["T"]==[T0.pair()[0],T1.pair()[1]],"nodes")
        vals=[[I(*v) for v in rec["values"]] for rec in data["rows"]]
        demand(all(len(v)==203 for v in vals),"node shape")
        self.table=transform(vals)

    def values(self,t):
        demand(T0.lo<=t.lo<=t.hi<=T1.hi,"outside panel")
        u=(t.inv()-MID)/HALF
        y=I((u.lo+u.hi)//2)
        rad=(u-y).mag()
        poly=[ONE,y]
        for _ in range(2,N):
            poly.append(2*y*poly[-1]-poly[-2])
        weights=[I(max(-S,v.lo-k*k*rad),min(S,v.hi+k*k*rad)) for k,v in enumerate(poly)]
        row=[sum(a*z for a,z in zip(weights,col)) for col in zip(*self.table)]
        return [P(row[i:j]) for i,j in ((0,41),(41,82),(82,123),(123,163),(163,203))]

    def normal(self,t,x0,x1):
        lo=self.values(t)[3]
        def check(a,b,level):
            value=lo.interval(I(a,b)).lo-ERR
            if value>0:
                return value,1
            if not level:
                return value,0
            m=(a+b)//2
            u,n=check(a,m,level-1)
            if not n:
                return u,0
            v,k=check(m,b,level-1)
            return min(u,v),n+k if k else 0
        return check(x0,x1,16)

    def exclude(self,a,b,x0,x1,depth=0):
        val,n=self.normal(I(a,b),x0,x1)
        if n:
            return [dict(T=I(a,b).pair(),cells=n,lower=fmt(val))]
        demand(depth<10,"normal test unresolved "+str((a,b,x0,x1)))
        m=(a+b)//2
        return self.exclude(a,m,x0,x1,depth+1)+self.exclude(m,b,x0,x1,depth+1)

    def ordered(self,a,b,depth=0):
        t=I(a,b)
        x=5*(pt(".21047")-I((a+b)//2))
        demand(0<x.lo==x.hi<X.hi,"trial point")
        upper=self.values(t)[4].interval(x).hi+ERR
        if upper<0:
            return [dict(T=t.pair(),trial=fmt(x.lo),upper=fmt(upper))]
        demand(depth<13,"ordered test unresolved "+str((a,b)))
        m=(a+b)//2
        return self.ordered(a,m,depth+1)+self.ordered(m,b,depth+1)

    def run(self):
        bounds=[v.interval(I(0,X.hi)).lo-ERR for v in self.values(I(T0.lo,T1.hi))[:3]]
        demand(min(bounds)>0,"Schur signs")
        lo,hi=scaled(".2071"),scaled(".20954")
        entry,exit=I(scaled(".2068"),lo),I(hi,scaled(".20956"))
        def restrict(t,x):
            return dict(T=t.pair(),x=x.pair(),P=(x/(16*G*G)).pair(),
                        small=self.exclude(t.lo,t.hi,0,x.lo),large=self.exclude(t.lo,t.hi,x.hi,X.hi))
        return dict(delta=D.pair(),g=G.pair(),budget=self.limits,schur=list(map(fmt,bounds)),
                    left=self.exclude(T0.lo,entry.lo,0,X.hi),
                    right=self.exclude(exit.hi,T1.hi,0,X.hi),
                    ordered=self.ordered(lo,hi),
                    entry=restrict(entry,I(scaled(".014"),scaled(".020"))),
                    exit=restrict(exit,I(scaled(".004"),scaled(".0052"))))


def continuous():
    d=pt(".05")
    g=pt(".4300436")
    k=1/(16*g*g)
    a,b,c=map(scaled,(".21732",".21786",".2185"))
    def cover(u,v,level=0):
        h=alpha(I(u,v),d).dd.hi
        if h<0:
            return [dict(T=I(u,v).pair(),upper=fmt(h))]
        demand(level<12,"no concavity")
        m=(u+v)//2
        return cover(u,m,level+1)+cover(m,v,level+1)
    def root(u,v,s):
        sign=lambda r:(alpha(I(r),d).v-k).sign()
        demand(sign(u)==s and sign(v)==-s,"missing root")
        while v-u>10**34:
            m=(u+v)//2
            test=sign(m)
            demand(test,"root precision")
            if test==s:
                u=m
            else:
                v=m
        t=I(u,v)
        response=alpha(t,d)
        demand(response.d.sign()==-s,"orientation")
        return dict(T=t.pair(),derivative=response.d.pair(),
                    certificate=certify(t,d,q="2.65",c="1.75"))
    return dict(delta=d.pair(),g=g.pair(),entry=root(a,b,-1),exit=root(b,c,1),
                alpha_concave=cover(a,c))


def run(path):
    first=Witness(path).run()
    second=continuous()
    return dict(**provenance((*CODE,"rectangle","upper_join","upper_bounds",
                "scaleup_field_witness"),[path]),first=first,second=second,passed=True,
                scope="At least one finite-jump entry and exit in two disjoint brackets. "
                      "Unique local continuous entry and exit in second window.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run((args.output.parent/"witness_nodes.json").resolve())
    write(args.output,result)
    for k in ("first","second"):
        for label in ("entry","exit"):
            print(k,label,result[k][label]["T"])
