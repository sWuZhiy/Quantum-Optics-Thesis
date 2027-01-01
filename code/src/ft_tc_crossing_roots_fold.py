"""Uniform Hessian of det S / x and a finite-displacement thermal fold."""
import argparse
from fractions import Fraction as Fr
import gzip
import json
from pathlib import Path

from ft_tc_crossing_roots import (ENTRY,EXIT,HALFWIDTH,hull_intersect,verified,write)
from ft_tc_crossing_roots_foldnodes import (HOME,CODE,EXTRA,inputs)
from ft_tc_crossing_roots_schur import (N,D,G,K,K0,MID,HALF,S,ZERO,ONE,I,pt,mid,scaled,
        fmt,enclose,demand,cos_lower,power,dyn,truncation,diff,cheb,derivative,dot,power_eval,
        R,load,INPUT)
from ft_tc_crossing_roots_warm import Panel
from ft_tc_global_report import ROOT,sha
from ft_tc_scale_field import provenance
from ft_tc_upper_join import box

T=I(ENTRY[0].lo,EXIT[0].hi)
BETA=T.inv()
FIELD=I(scaled(".001"),scaled(".020"))
ALL_G=G+I(-HALFWIDTH.hi,HALFWIDTH.hi)
ALL_Z=I(0,4*S)
UNIT=pt("1e-6")
BASE=INPUT.parent
CODES=(*CODE,"crossing_roots_fold","crossing_roots","crossing_roots_warm",
       "crossing_roots_cold","upper_bounds","upper_join","global_report")


def nodes(z):
    path=HOME/f"coeff{z}.json.gz"
    obj=json.loads(gzip.decompress(path.read_bytes()))
    files=[ROOT/"code"/"src"/f"ft_tc_{s}.py" for s in CODE]+inputs(z)
    demand(obj["hashes"]=={p.relative_to(ROOT).as_posix():sha(p) for p in files} and
           (obj["z"],obj["N"],obj["K"],obj["delta"])==(z,N,K,(D+UNIT*z).pair()),
           "fold coefficients")
    table=[[I(*p) for p in row] for row in obj["values"]]
    demand(len(table)==N and all(len(row)==4*K+1 for row in table),"table shape")
    return list(zip(*table))


def lebesgue():
    total=0
    for j in range(128):
        u=I(j*S//32,(j+1)*S//32)
        v=[(1-u)*(2-u)*(4-u)/8,u*(2-u)*(4-u)/3,
           -u*(1-u)*(4-u)/4,u*(1-u)*(2-u)/24]
        total=max(total,sum(z.mag() for z in v))
    demand(total<4*S,"interpolation norm")
    return I(total)


def cheb_budget():
    r=HALF*enclose((Fr(R)+Fr(1,R))/2)
    d=I(D.lo,(D+4*UNIT).hi)
    b,c=MID-r,MID+r
    demand(cos_lower(2*r*d/((b*d).exp()-1)).lo>0 and
           cos_lower(r*(d+pt(".8"))).lo>0,"Chebyshev branch")
    x=pt(".026")
    l=(c*K0*x).exp()
    q=2*dyn(c,x)*l
    a=2*l/(1-q)
    demand(q.hi<S and (2*(1+a)*(1+a)/x).hi<10**5*S and
           (4*(1+a)*a/(1-q)).hi<10**5*S,"node majorants")
    return [enclose(Fr(4*10**5*N**(2*j),R**N)/(1-Fr(N+1,N)**(2*j)/R))
            /power(HALF,j) for j in range(3)]


def contour(k,radius=pt(".026")):
    """Complex beta and Delta discs for Hermite errors and g dependence."""
    h=pt(".4")
    r=pt(".01")
    x=radius
    b,c=MID-HALF-h,MID+HALF+h
    rd=b*D-c*r
    phase=h*D+c*r
    demand(rd.lo>0 and cos_lower(2*phase/(rd.exp()-1)).lo>0 and
           cos_lower(phase+pt(".8")*h).lo>0,"Delta contour")
    l=(c*x*I(max(k.hi,K0.hi))).exp()
    q=2*dyn(c,x)*l
    a=2*l/(1-q)
    m=a/(1-q)
    n=m*(1+q)/(1-q)
    f=2*(1+a)*(1+a)/x
    h1=4*(1+a)*m
    h2=4*((1+a)*n+m*m)
    # Entrywise majorants for the neglected powers j>8 or p>K.
    far=pt(".7")
    lfar=(c*far*I(max(k.hi,K0.hi))).exp()
    w=2*dyn(c,far)*lfar
    small=power(x/far,K+1)*sum(2*lfar*power(w,i) for i in range(9))
    extra=a*power(q,9)
    u=small+extra
    v=9*small+extra*(10+q/(1-q))
    residual=4*((1+a)*v+m*u)
    g1=4*UNIT
    cases=[I(j*S//32,(j+1)*S//32) for j in range(128)]
    demand(max((u*(u-1)*(u-2)*(u-4)).mag() for u in cases)<16*S,
           "interpolation product")
    rho=r/(r-g1)*power(g1/(r-g1),4)/16
    demand(q.hi<S and r.lo>g1.hi,"complex radii")
    return x,h,f,h1,h2,residual,rho


def tails(model,x):
    """Absolute coefficient mass of det residual, weighted by 1, m, m^2."""
    b0,b1=MID-HALF,MID+HALF
    # At any real longitudinal-field node, M8 differs coefficientwise by
    # at most exp(9 beta |d-d0|). Remaining bounds use the all-down weight.
    base=truncation(model.mid,x)
    corr=(9*b1*4*UNIT).exp()
    tr=base["tr"]*corr
    l=(K0*b1*x).exp()
    q=dyn(b1,x)*l
    a=l/(1-q)
    n=a/(1-q)
    n2=n*(1+q)/(1-q)
    g=q/(1-q)
    r=tr*power(l,9)*g
    r1=r*(10+g)
    r2=r*(100+21*g+2*g*g)
    far=pt(".7")
    v=(K0*b1*far).exp()
    y=dyn(b1,far)*v
    small=power(x/far,K+1)*sum(v*power(y,j) for j in range(9))
    r,r1,r2=r+small,r1+9*small,r2+81*small
    demand(x.hi<far.lo and q.hi<S,"tail domain")
    return 4*(1+a)*r,4*((1+a)*r1+n*r),4*((1+a)*r2+2*n*r1+n2*r)


def interpolation_errors(model,g,r,cap):
    k=1/(16*g*g)
    dk=I((k-K0).mag())
    mult=lebesgue()
    x,h,f,h1,h2,miss,rho=contour(k,pt('.016') if r.hi<=scaled('.012') else pt('.026'))
    c=MID+HALF+h
    a0,a1,a2=cheb_budget()
    # All six entries are ordered (F,Fx,Fb,Fxx,Fxb,Fbb).
    delta=c*dk
    eps=(f+delta*h1)*rho+delta*delta*x*h2/2+mult*delta*miss
    dist=x-r
    out=[eps,eps/dist,eps/h,2*eps/(dist*dist),eps/(dist*h),2*eps/(h*h)]
    demand(0<r.lo<=r.hi<cap.lo and cap.hi<x.lo and dist.lo>0,"field radii")
    # beta derivatives of the real-node residuals.
    d=I(D.lo,(D+4*UNIT).hi)
    low=MID-HALF
    w=(-(d+pt(".8"))*(MID+HALF)/2).exp()
    demand(w.lo>scaled(".1") and (I(2*S)*pt(".221")*pt(".221")*11).hi<2*S,
           "lambda second derivative")
    u0,u1,u2=tails(model,cap)
    gap=cap-r
    y=r/gap
    db=pt(".45")*u1+2*y*u0/low
    dbb=(pt(".45")*pt(".45")*u2+2*u1+
         pt("1.8")*y*u1/low+4*(y+2*y*y)*u0/(low*low))
    # Bound the derivative in x of the beta residual on an intermediate circle.
    z=(r+cap)/2
    db_extra=pt(".45")*u1+2*z*u0/(low*(cap-z))
    val=u0/cap
    rest=[val,val/gap,db/cap,2*val/(gap*gap),db_extra/(cap*(z-r)),dbb/cap]
    # F and H interpolation on the beta axis, H multiplied by beta*(k-k0).
    b=MID+HALF
    q0=a0+dk*b*a0
    q1=a1+dk*(b*a1+a0)
    q2=a2+dk*(b*a2+2*a1)
    cheb_err=[q0,q0/dist,q1,2*q0/(dist*dist),q1/dist,q2]
    err=[u+mult*(v+w) for u,v,w in zip(out,rest,cheb_err)]
    return [I(-e.hi,e.hi) for e in err]


def newton_coeff(v):
    a,b,c,d=v
    first=b-a
    second=(c-b-first)/2
    third=((d-c)/2-(c-b))/3
    return a,first,second,(third-second)/4


def make_tables():
    tables=[nodes(z) for z in (0,*EXTRA)]
    result=[]
    for i in range(4*K+1):
        at=[newton_coeff(v) for v in zip(*(row[i] for row in tables))]
        result.append([(u,derivative(u),derivative(derivative(u))) for u in zip(*at)])
    return result


def combine(rows,z):
    v0,v1,v2,v3=rows
    return v0+z*(v1+(z-1)*(v2+(z-2)*v3))


class Fold:
    def __init__(self,table,model,g,r=pt(".02"),cap=pt(".022")):
        self.g=g
        self.dk=1/(16*g*g)-K0
        self.table=table
        self.err=interpolation_errors(model,g,r,cap)
        self.r=r

    def panel(self,b,z):
        demand(BETA.lo<=b.lo<=b.hi<=BETA.hi and
               ALL_Z.lo<=z.lo<=z.hi<=ALL_Z.hi,"temperature/Delta range")
        weights=cheb((b-MID)/HALF)
        u=[]
        for j in range(3):
            row=[combine([dot(weights,col[j]) for col in item],z)/power(HALF,j)
                 for item in self.table]
            u.append(row)
        # Add -beta*(k-k0)*H. F has degree 2K-1, H has degree 2K.
        v=[]
        for j,row in enumerate(u):
            base=row[:2*K]+[ZERO]
            h=row[2*K:]
            dh=u[j-1][2*K:]
            v.append([a-self.dk*(b*t+j*s) for a,t,s in zip(base,h,dh)])
        f,fb,fbb=v
        return [f,diff(f),fb,diff(diff(f)),diff(fb),fbb]

    def evaluate(self,b,z,x):
        demand(FIELD.lo<=x.lo<=x.hi<=min(self.r.hi,FIELD.hi),"field")
        return [power_eval(p,x)+e for p,e in zip(self.panel(b,z),self.err)]

def dnorm():
    # Sum of absolute derivatives of the four Lagrange basis functions.
    total=0
    for j in range(128):
        u=I(j*S//32,(j+1)*S//32)
        v=[(-14+14*u-3*u*u)/8,(8-12*u+3*u*u)/3,(-4+10*u-3*u*u)/4,
           (2-6*u+3*u*u)/24]
        total=max(total,sum(z.mag() for z in v))
    return I(total)


def dz_error(model,g,r,cap):
    """Derivative in z=(Delta-.04)*10^6. No derivative of node errors."""
    k=1/(16*g*g)
    dk=I((k-K0).mag())
    x,h,f,h1,h2,miss,rho=contour(k)
    demand(r.hi<cap.lo<x.lo,"derivative radius")
    delta=(MID+HALF+h)*dk
    a0=cheb_budget()[0]
    u0=tails(model,cap)[0]
    # Four differentiated factors of the interpolation product, plus
    # one derivative of the Cauchy denominator.
    phase=UNIT/(pt(".01")-4*UNIT)
    return (f*rho*(16+phase)+dnorm()*(delta*delta*x*h2/2+delta*miss+
                                      u0/cap+(1+delta)*a0))


def dz(model,foo,b,z,x,r,cap):
    weights=cheb((b-MID)/HALF)
    def calc(v):
        _,a,c,d=[dot(weights,col[0]) for col in v]
        return a+(2*z-1)*c+(3*z*z-6*z+2)*d
    vals=[calc(item) for item in foo.table]
    f=power_eval(vals[:2*K],x)-b*foo.dk*power_eval(vals[2*K:],x)
    err=dz_error(model,foo.g,r,cap)
    return f+I(-err.hi,err.hi)


def eta(model,foo,b,z,x,r,cap):
    demand(abs(foo.dk.lo)+abs(foo.dk.hi)<1000,"coefficient for centre coupling only")
    weights=cheb((b-MID)/HALF)
    row=[combine([dot(weights,col[0]) for col in v],z) for v in foo.table[2*K:]]
    _,_,_,h1,h2,_,rho=contour(K0)
    # H=partial_eta det, hence the m-weighted mass.
    err=h1*rho+lebesgue()*(tails(model,cap)[1]+cheb_budget()[0])
    err+=b*r*I(foo.dk.mag())*h2
    return power_eval(row,x)+I(-err.hi,err.hi)


def split(x):
    u=mid(x).lo
    return I(x.lo,u),I(u,x.hi)


def trace():
    d=D+ALL_Z*UNIT
    v=(-d*BETA).exp()
    w=(-(d+pt(".8"))*BETA/2).exp()
    disc=((1-v)*(1-v)+4*w*w).sqrt()
    gap=2*disc/(1+v+disc)
    q=dyn(I(BETA.hi),I(FIELD.hi))
    lower=gap-2*q/(1-q)
    demand(q.hi<S and lower.lo>0,"positive trace of Schur complement")
    return lower


MU=pt(".003")


def convexity(model,table):
    foo=Fold(table,model,ALL_G)
    r,cap=pt(".020"),pt(".022")
    dz_bound=dz(model,foo,BETA,ALL_Z,FIELD,r,cap)
    demand(dz_bound.lo>0,"longitudinal derivative")
    u=foo.evaluate(BETA,ALL_Z,I(FIELD.lo))[1]
    v=foo.evaluate(BETA,ALL_Z,I(FIELD.hi))[1]
    demand(u.hi<0<v.lo,"field stationary point")
    rows=[]
    def visit(b,field,depth):
        xx,xb,bb=foo.evaluate(b,ALL_Z,field)[3:]
        det=(xx-MU)*(bb-MU)-xb*xb
        if xx.lo>MU.hi and det.lo>0:
            rows.append(dict(beta=b.pair(),x=field.pair(),Fxx=xx.pair(),Fxb=xb.pair(),
                             Fbb=bb.pair(),det_shifted=det.pair()))
            return
        demand(depth<8,"Hessian not positive")
        if depth%2:
            for z in split(b):
                visit(z,field,depth+1)
        else:
            for x in split(field):
                visit(b,x,depth+1)
    visit(BETA,FIELD,0)
    return dict(dz=dz_bound.pair(),mu=MU.pair(),Fx_edges=[u.pair(),v.pair()],
                trace=trace().pair(),Hessian=rows)


def minimizer(foo,z):
    # The approximate solution only picks a trial point. The following
    # supporting-quadratic estimate is independent of iteration accuracy.
    b,x=mid(pt(".2082").inv()),pt(".0112")
    for _ in range(4):
        _,a,c,u,v,w=map(mid,foo.evaluate(b,z,x))
        det=u*w-v*v
        x,b=mid(x-(a*w-c*v)/det),mid(b-(u*c-v*a)/det)
    val,a,c,_,_,_=foo.evaluate(b,z,x)
    db,dx=I(c.mag()),I(a.mag())
    residual=(db*db+dx*dx).sqrt()
    minimum=I((val-residual*residual/(2*MU)).lo,val.hi)
    rad=I(-(residual/MU).hi,(residual/MU).hi)
    return minimum,hull_intersect(b+rad,BETA),hull_intersect(x+rad,FIELD)


def locate(model,table,g):
    r,cap=pt(".012"),pt(".013")
    foo=Fold(table,model,g,r,cap)
    lo,hi=0,4*S
    demand(minimizer(foo,ZERO)[0].hi<0 and minimizer(foo,I(hi))[0].lo>0,
           "no fold crossing")
    z=I(lo,hi)
    initial=dz(model,foo,BETA,z,FIELD,pt(".02"),pt(".022"))
    demand(initial.lo>0,"increasing minimum")
    logs=[]
    for _ in range(12):
        v,_,_=minimizer(foo,mid(z))
        new=hull_intersect(z,mid(z)-v/initial)
        logs.append(dict(z=mid(z).pair(),value=v.pair(),image=new.pair()))
        if new.hi-new.lo>=(z.hi-z.lo)*95//100:
            break
        z=new
    # Independent signs on the two outside edges of a slightly larger interval.
    width=z.hi-z.lo
    left,right=I(z.lo-width),I(z.hi+width)
    demand(left.lo>=0 and right.hi<=4*S,"fold guard interval")
    results=[minimizer(foo,y)[0] for y in (left,right)]
    demand(results[0].hi<0<results[1].lo,"fold guard signs")
    first,b,x=minimizer(foo,z)
    demand(not first.sign() and FIELD.lo<x.lo<x.hi<r.lo and BETA.lo<b.lo<b.hi<BETA.hi,
           "fold minimum enclosure")
    # Centered multivariate interval Newton for F_x=F_beta=0. The fold
    # condition F=0 and the z range are already independently established.
    for _ in range(5):
        _,a,c,_,_,_=foo.evaluate(mid(b),z,mid(x))
        xx,xb,bb=foo.evaluate(b,z,x)[3:]
        det=xx*bb-xb*xb
        demand(det.lo>0,"inverse Hessian")
        x,b=(hull_intersect(x,mid(x)-(bb*a-xb*c)/det),
             hull_intersect(b,mid(b)-(xx*c-xb*a)/det))
    temp=b.inv()
    k=1/(16*g*g)
    rec=dict(g=g.pair(),z=z.pair(),delta=(D+UNIT*z).pair(),T=temp.pair(),beta=b.pair(),
             x=x.pair(),P=(x*k).pair(),critical_test=first.pair(),dz=initial.pair(),
             guards=[dict(z=w.pair(),minimum=u.pair()) for w,u in zip((left,right),results)],
             Newton=logs,errors=[a.pair() for a in foo.err])
    if g.lo==g.hi==G.lo:
        h=eta(model,foo,b,z,x,r,cap)
        fd=dz(model,foo,b,z,x,r,cap)/UNIT
        xx,xb,bb=foo.evaluate(b,z,x)[3:]
        curvature=bb-xb*xb/xx
        demand(curvature.lo>0 and fd.lo>0 and h.hi<0,"fold coefficients")
        scale=(2*fd/curvature).sqrt()
        rec.update(eta=h.pair(),F_Delta=fd.pair(),curvature=curvature.pair(),
                   width_over_sqrt=(2*temp*temp*scale).pair(),
                   abs_Q_over_sqrt=(-x*curvature*scale/h).pair())
    return rec


def run():
    source=BASE/"roots.json"
    demand(verified(source)["passed"],"missing fixed-g proof")
    model=load(BASE/"nodes.json.gz")
    table=make_tables()
    for p,q in zip(nodes(0),model.cols,strict=True):
        demand(all(not (u-v).sign() for u,v in zip(p,q,strict=True)),"different base tables")
    p=Panel(3,4)
    ranges=[p.cover(BETA.lo,BETA.hi,a,b) for a,b in ((0,FIELD.lo),(FIELD.hi,scaled(".56")))]
    full=convexity(model,table)
    folds=[locate(model,table,I(g)) for g in (ALL_G.lo,G.lo,ALL_G.hi)]
    for a,b in zip(folds,folds[1:]):
        demand(box(a["delta"]).hi<box(b["delta"]).lo,"fold ordering")
    files=[source,BASE/"nodes.json.gz",*[HOME/f"coeff{z}.json.gz" for z in (0,*EXTRA)]]
    return dict(**provenance(CODES,files),passed=True,convexity=full,outer=ranges,folds=folds,
                T=T.pair(),field=FIELD.pair(),g=ALL_G.pair(),delta=(D+UNIT*ALL_Z).pair(),
                scope="Two first-order transitions below the fold, one isolated nonzero "
                      "coexistence at the fold, and no thermal onset beyond it.")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    demand(not args.output.exists(),"output exists")
    write(args.output,run())
