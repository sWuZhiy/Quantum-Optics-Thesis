"""Continuous thermal fold at and above Delta=.05.

Resolve the conditional Schur determinant near x=0 without tracking a
truncated Taylor root at nonzero field.
"""
import argparse
from fractions import Fraction as Fr
import gzip
import json
from pathlib import Path

from ft_tc_crossing_roots import (CENTRES,HALFWIDTH,alpha,concavity,write,verified,box)
from ft_tc_crossing_roots_schur import (N,INPUT,I,S,ONE,ZERO,pt,fmt,mid,scaled,demand,
        enclose,cos_lower,dot,power,cheb,dyn,power_eval)
from ft_tc_crossing_roots_warm import (CENTRAL,Panel,Q,C,axes,panel_path,
                                      transform,exponential,P)
from ft_tc_scale_field import provenance

BASE=INPUT.parent
SUPPORT=I(*map(scaled,CENTRAL[5]))
T=I(scaled(".21745"),scaled(".21828"))
D=I(scaled(".05"),scaled(".050002"))
G=CENTRES[5]
GBAND=G+I(-HALFWIDTH.hi,HALFWIDTH.hi)
K=1/(16*GBAND*GBAND)
X=pt(".003")
DEG=10


def majorants():
    a,b=axes(3)
    e=14
    r=b*enclose((Fr(e)+Fr(1,e))/2)
    lo,hi=a-r,a+r
    d=I(D.lo)
    demand(cos_lower(2*r*d/((lo*d).exp()-1)).lo>0 and
           cos_lower((d+pt(".8"))*r).lo>0,"branch")
    radius=pt(".6")
    z=2*dyn(hi,radius)
    m=I(max((2*power(z,3)).hi,(z*z/radius).hi))
    demand(z.lo>S and X.hi<radius.lo,"cutoff")
    err=m*enclose(Fr(4,e**N)/(1-Fr(1,e)))
    return radius,m,err


class Local:
    def __init__(self):
        # Panel also verifies hashes and the exact grid.
        self.control=Panel(3,5)
        doc=json.loads(gzip.decompress(panel_path(3,5).read_bytes()))
        vals=[[I(*v) for i,v in enumerate(row) if i%41<DEG] for row in doc["values"]]
        self.cols=list(zip(*transform(vals)))
        self.r,self.m,self.err=majorants()

    def ingredients(self,b,d):
        weights=cheb((b-self.control.mid)/self.control.half)
        u=[dot(weights,v) for v in self.cols]
        rows=[]
        for j in range(13):
            n=j//3 if j<12 else 1
            span=(n+1)*b*(d-I(D.lo))
            factor=I(-span.hi,span.hi).exp()
            start=j*DEG
            v=[]
            for l in range(DEG):
                err=(self.err/power(self.r,l)).hi
                w=u[start+l]+I(-err,err)
                demand(w.hi>=0,"negative node")
                c=I(max(0,w.lo),w.hi)*factor
                v.append(ZERO if l<n or (not n and l>0) else c)
            v.append(I(0,(self.m*factor/power(self.r,DEG)).hi))
            rows.append(P([c*power(X,i) for i,c in enumerate(v)]))
        return rows

    def evaluate(self,t,d=D):
        b=t.inv()
        p=self.ingredients(b,d)
        x=P([ZERO,X]+[ZERO]*(DEG-1))
        l=exponential(b*K*X,DEG)
        theta=x*C
        w=2*Q*l-x*(Q*Q)-p[-1]
        r=l-theta
        def entry(j):
            a,u,e,f=p[j:12:3]
            c=r*r*((l if j!=1 else 0)-a)-(l-2*theta)*u-e
            tail=f-2*theta*e+theta*theta*u
            return w*c-tail*(2*Q)
        aa,ab,bb=map(entry,(0,1,2))
        det=(aa*bb-ab*ab).exact_zeros(1)
        field=I(0,S)
        return [v.interval(field) for v in (w,r,aa+bb)]+[det.interval(field,2)/(X*X)]

    def cover(self,t,level=0):
        vals=self.evaluate(t)
        if min(v.lo for v in vals)>0:
            return [dict(T=t.pair(),lower=[fmt(v.lo) for v in vals])]
        demand(level<16,"continuous Schur unresolved "+str(t.pair()))
        m=mid(t).lo
        return self.cover(I(t.lo,m),level+1)+self.cover(I(m,t.hi),level+1)


def peak(d,curv):
    """Unique maximum supplied by concavity and orientation at the edges."""
    t=T
    for _ in range(12):
        c=mid(t)
        h=alpha(t,d).dd
        q=I(max(curv.lo,h.lo),min(curv.hi,h.hi))
        nxt=c-alpha(c,d).d/q
        val=I(max(t.lo,nxt.lo),min(t.hi,nxt.hi))
        if val.hi-val.lo>=(t.hi-t.lo)*9//10:
            break
        t=val
    demand(t.lo>T.lo and t.hi<T.hi,"interior peak")
    return t,alpha(t,d).v


def locate(g,curvature):
    k=1/(16*g*g)
    d=D
    logs=[]
    for _ in range(12):
        t,_=peak(d,curvature)
        derivative=alpha(t,d,0,1).d
        demand(derivative.hi<0,"peak derivative")
        c=mid(d)
        _,a=peak(c,curvature)
        nxt=c-(a-k)/derivative
        val=I(max(d.lo,nxt.lo),min(d.hi,nxt.hi))
        logs.append(dict(delta=c.pair(),height=(a-k).pair(),image=val.pair()))
        if val.hi-val.lo>=(d.hi-d.lo)*9//10:
            break
        d=val
    t,a=peak(d,curvature)
    dz=alpha(t,d,0,1).d
    dt=alpha(t,d).dd
    width=2*(2*dz/dt).sqrt()
    demand(not (a-k).sign() and d.hi-d.lo<10**20 and t.hi-t.lo<10**23 and
           dt.hi<0 and dz.hi<0,"continuous fold")
    return dict(g=g.pair(),delta=d.pair(),T=t.pair(),alpha_TT=dt.pair(),
                alpha_Delta=dz.pair(),width_over_sqrt=width.pair(),Newton=logs)


def run():
    source=BASE/"roots.json"
    demand(verified(source)["passed"],"fixed-g comparison")
    proof=concavity(D)
    curvature=I(min(box(row["alpha_TT"]).lo for row in proof),
                max(box(row["alpha_TT"]).hi for row in proof))
    demand(curvature.hi<0,"concavity")
    signs=[alpha(I(y),D).d for y in (T.lo,T.hi)]
    demand(signs[0].lo>0 and signs[1].hi<0,"peak direction")
    heights=[peak(I(z),curvature)[1]-K for z in (D.lo,D.hi)]
    dd=alpha(T,D,0,1).d
    demand(heights[0].lo>0 and heights[1].hi<0 and dd.hi<0,"fold existence")
    rows=[locate(I(g),curvature) for g in (GBAND.lo,G.lo,GBAND.hi)]
    local=Local()
    cells=local.cover(T)
    ranges=[]
    for t,x0 in ((I(SUPPORT.lo,T.lo),0),(I(T.hi,SUPPORT.hi),0),(T,X.hi)):
        b=t.inv()
        ranges.append(local.control.cover(b.lo,b.hi,x0,scaled(".56")))
    code=("crossing_roots_continuous","crossing_roots","crossing_roots_schur",
          "crossing_roots_cold","crossing_roots_warm","crossing_roots_nodes",
          "rectangle","rectangle_nodes","enclosure","global","scale_field",
          "scaleup_field_fold","upper_bounds","upper_join","global_report","open_trace")
    return dict(**provenance(code,[source,panel_path(3,5)]),passed=True,delta=D.pair(),
                g=GBAND.pair(),T=T.pair(),x=X.pair(),alpha_TT=curvature.pair(),
                derivatives=[u.pair() for u in signs],heights=[v.pair() for v in heights],
                alpha_Delta=dd.pair(),folds=rows,small=cells,outer=ranges,concavity=proof,
                scope="Two continuous roots below the fold, isolated zero curvature at "
                      "the fold, and no positive-displacement coexistence at or beyond it.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
