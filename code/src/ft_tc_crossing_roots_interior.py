"""Check the ordered branch between the two finite jumps."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_fold import (BASE,ALL_G,ALL_Z,BETA,FIELD,Fold,K0,MID,HALF,
        I,S,ONE,ZERO,pt,scaled,demand,mid,fmt,power_eval,diff,combine,contour,
        tails,lebesgue,cheb_budget,dot,cheb,load,make_tables,verified,write,box,split)
from ft_tc_crossing_roots_schur import dyn,errors
from ft_tc_scale_field import provenance


def pm(u):
    return I(-u.hi,u.hi)


def square(a):
    return I(0,(I(a.mag())*I(a.mag())).hi) if not a.sign() else a*a


def eta_errors(model,g):
    x,h,f,h1,h2,miss,rho=contour(1/(16*g*g))
    b,c=MID-HALF,MID+HALF+h
    r,cap=pt(".020"),pt(".022")
    radius=x-r
    delta=I((1/(16*g*g)-K0).mag())
    # H(k) from H(k0), analytic remainder on the large polydisc.
    wide=h1*rho+c*delta*x*h2
    _,m,n=tails(model,cap)
    a0,a1,a2=cheb_budget()
    q,yi=cap-r,(r+cap)/2
    db=pt(".45")*n+2*m*yi/(b*(cap-yi))
    weight=lebesgue()
    errs=[wide+weight*(m+a0),
          wide/radius+weight*(m+a0)/q,
          wide/h+weight*(db+a1),
          2*wide/(radius*radius)+2*weight*(m+a0)/(q*q),
          wide/(radius*h)+2*weight*(db+a1)/q,
          2*(wide+weight*miss)/(h*h)+weight*a2]
    return list(map(pm,errs))


class Ordered:
    def __init__(self,table,model,g,z,eps):
        self.foo=Fold(table,model,g)
        self.z=z
        self.eps=eps
        self.he=eta_errors(model,g)
        x,h,_,_,h2,_,_=contour(1/(16*g*g))
        self.xgap=x-I(FIELD.hi)
        self.h=h
        self.mass=h2
        e=eps*h2
        self.eta_variation=[pm(e),pm(e/self.xgap),pm(e/h)]
        tol=eps*e/2
        self.second=[pm(tol),pm(tol/self.xgap),pm(tol/h),pm(2*tol/(self.xgap*self.xgap)),
                     pm(tol/(self.xgap*h)),pm(2*tol/(h*h))]
        self.saved={}

    def panel(self,b):
        key=b.lo,b.hi
        if key in self.saved:
            return self.saved[key]
        weights=cheb((b-MID)/HALF)
        n=len(self.foo.table)//2
        def row(j):
            terms=[combine([dot(weights,col[j]) for col in v],self.z)
                   for v in self.foo.table[n:]]
            return [q/(HALF if j==1 else HALF*HALF if j==2 else ONE) for q in terms]
        a,d,c=row(0),row(1),row(2)
        hterms=a,diff(a),d,diff(diff(a)),diff(d),c
        data=self.foo.panel(b,self.z),hterms
        self.saved[key]=data
        return data

    def bounds(self,b,x):
        fs,hs=self.panel(b)
        f,fx,fb,fxx,fxb,fbb=[power_eval(v,x)+e for v,e in zip(fs,self.foo.err)]
        if f.lo>0:
            return "normal",f.lo
        h=[power_eval(v,x)+e for v,e in zip(hs,self.he)]
        he,hxe,hbe=[v+e for v,e in zip(h,self.eta_variation)]
        demand(he.hi<0,"eta sign")
        demand((x*hxe-he).lo>0,"positive mixed derivative")
        if fx.hi<0:
            return "below_stationary",-fx.hi
        shift=-(x*f)/he
        demand(shift.hi>=-self.eps.hi,"physical eta range")
        shift=I(max(shift.lo,-self.eps.hi),min(shift.hi,0))
        row=[x*f,f+x*fx,x*fb,2*fx+x*fxx,fb+x*fxb,x*fbb]
        a,ax,ab,axx,axb,abb=[v+shift*u+err for v,u,err in zip(row,h,self.second)]
        if ax.sign():
            return "nonstationary",min(abs(ax.lo),abs(ax.hi))
        etab=-ab/he
        j=axb+hxe*etab
        if j.hi>=0:
            return None
        u=-self.eps/b
        if etab.hi<u.lo or etab.lo>0:
            return "monotone",-j.hi
        if axx.lo<=0:
            return None
        e=I(max(u.lo,etab.lo),min(0,etab.hi))
        eta=1+shift
        etabb=-(abb+2*hbe*e+pm(self.mass)*square(e)-square(axb+hxe*e)/axx)/he
        curvature=etabb/eta-square(e/eta)
        if curvature.lo<=0:
            return None
        return "curved",(-j.hi,curvature.lo)

    def certify(self,b,x,depth=0):
        flag=self.bounds(b,x)
        if flag:
            return [(b,x,flag)]
        demand(depth<20,"thermal interior "+str((b.pair(),x.pair())))
        if depth%2:
            return [row for bb in split(b) for row in self.certify(bb,x,depth+1)]
        return [row for xx in split(x) for row in self.certify(b,xx,depth+1)]

def point_intervals(obj,model,t):
    """T inside the ordered branch, Delta=.04 and centre g."""
    b=t.inv()
    full,coeff=obj.panel(b)
    x=FIELD
    u=x
    for _ in range(5):
        c=power_eval(full[3],u)+obj.foo.err[3]
        m=mid(u)
        clip=m-(power_eval(full[1],m)+obj.foo.err[1])/c
        u=I(max(clip.lo,u.lo),min(clip.hi,u.hi))
    x=I(u.lo,x.hi)
    shift=I(-obj.eps.hi,0)
    e0,_=errors(model.mid,pt(".0145"),pt(".0165"))
    radius=pt(".04")
    l=(b*K0*radius).exp()
    z=l*dyn(b,radius)
    a=l/(1-z)
    m=a/(1-z)
    n=m*(1+z)/(1-z)
    mass=4*((1+a)*n+m*m)
    demand(z.hi<S,"moment radius")
    for level in range(18):
        fx=full
        err=obj.foo.err
        if x.hi<=scaled(".0145"):
            err=(e0[0],e0[1],e0[3],e0[2])
        f,g,fb,c=[power_eval(v,x)+e for v,e in zip(fx[:4],err)]
        h,hx,hb=[power_eval(v,x)+e for v,e in zip(coeff[:3],obj.he)]
        he=h+pm(I(shift.mag())*mass)
        y=mid(x)
        f=power_eval(fx[0],y)+err[0]+(x-y)*g
        v=-(x*f)/he
        shift=I(max(shift.lo,v.lo),min(shift.hi,v.hi))
        y=mid(x)
        d=power_eval(fx[1],y)+err[1]
        err2=square(shift)*mass/2
        target=(shift*(x*hx-h)+pm(err2*(1+x/(radius-x))))/(x*x)
        u=y-(d+target)/c
        x=I(max(x.lo,u.lo),min(x.hi,u.hi))
    eta=1+shift
    etab=-(x*fb+shift*hb+pm(square(shift)*obj.mass/(2*obj.h)))/he
    # shift<=0. The mean-value bound is adequate at |shift|<1e-6.
    log=shift/I(eta.lo,S)
    energy=etab/eta
    entropy=b*energy-log
    return dict(T=t.pair(),x=x.pair(),P=(K0*x).pair(),eta=eta.pair(),
                E=energy.pair(),S=entropy.pair(),D=(log/b).pair())


def run():
    from ft_tc_crossing_roots_fold import G
    source=BASE/"amplitude.json"
    doc=verified(source)
    demand(doc["passed"],"ordered amplitude")
    eps=box(doc["first"]["epsilon"])
    model=load(BASE/"nodes.json.gz")
    table=make_tables()
    job=Ordered(table,model,ALL_G,ALL_Z,eps)
    cells=job.certify(BETA,FIELD)
    records=[]
    for b,x,(name,test) in cells:
        vals=list(test) if name=="curved" else [test]
        demand(min(vals)>0,"interior bound")
        records.append(dict(beta=b.pair(),x=x.pair(),case=name,lower=list(map(fmt,vals))))
    job=Ordered(table,model,G,ZERO,eps)
    values=[]
    for label,a,b in (("E",".2079337",".2079346"),("S",".2079369",".2079378")):
        rows=[point_intervals(job,model,pt(t)) for t in (a,b)]
        demand(box(rows[0][label]).lo>0>box(rows[1][label]).hi,"thermal zeros")
        values.append(dict(quantity=label,T=I(scaled(a),scaled(b)).pair(),tests=rows))
    demand(box(values[0]["T"]).hi<box(values[1]["T"]).lo,"thermal peaks not resolved")
    code=("crossing_roots_interior","crossing_roots_fold","crossing_roots_foldnodes",
          "crossing_roots_schur","crossing_roots_amplitude","scale_field","enclosure",
          "upper_join","upper_bounds","global_report","open_trace")
    files=[source,BASE/"nodes.json.gz",*[BASE/"fold"/f"coeff{z}.json.gz" for z in (0,1,2,4)]]
    return dict(**provenance(code,files),passed=True,cells=records,centres=values,
                scope="P decreases on heating inside each finite-jump pocket. The energy "
                      "difference vanishes at a lower temperature than the entropy difference.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
