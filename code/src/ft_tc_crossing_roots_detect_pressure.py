"""Quadratic and linear majorants at the two coexistence temperatures.

The Newton iteration only proposes the centre of each ordered well. All
statements about the pressure are checked by a separate polynomial test.
"""
from ft_tc_crossing_roots_detect_static import (
    HERE,OUT,S,I,ZERO,ONE,pt,mid,scaled,demand,fmt,power,D,G,K0,SLOPE,H0,X,H1,
    TR,FAR,NEAR,MLOW,PROOF,FILES,outer,Static,lower,upper,gauge,PI,load,write,
    provenance,mag,power_eval,pm,prove,exp)
from ft_tc_crossing_roots import verified,box


def seq(row):
    return [i*w for i,w in enumerate(row) if i]


def proposed(obj,omega,initial):
    """Find approximate x,d and curvatures. Numerical proposals are not bounds."""
    b=obj.b
    dm=(omega-1)*K0
    def jets(x,d):
        rows=[[ZERO,ZERO,ZERO,ZERO] for i in range(3)]
        for j,w in enumerate(obj.weight):
            k=(j+1)*b
            p=k*dm
            factor=w*(k*(d-dm*x)).exp()
            for l,row in enumerate(rows):
                v=obj.terms[3*j+l]
                h=x/X
                a=power_eval(v,h)
                u=power_eval(seq(v),h)/X
                t=power_eval(seq(seq(v)),h)/(X*X)
                row[0]-=factor*a
                row[1]-=factor*(u-p*a)
                row[2]-=factor*(t-2*p*u+p*p*a)
                row[3]-=factor*k*a
        (a,ax,axx,ad),(y,yx,yxx,yd),(v,vx,vxx,vd)=rows
        a+=1
        v+=1
        f=a*v-y*y
        fx=ax*v+a*vx-2*y*yx
        fxx=axx*v+2*ax*vx+a*vxx-2*yx*yx-2*y*yxx
        fd=ad*v+a*vd-2*y*yd
        return [mid(r) for r in (f,fx,fxx,fd)]
    _,l,_,p=jets(ZERO,ZERO)
    slope=mid(-l/p)
    x=mid(initial)
    d=ZERO
    for _ in range(9):
        f,fx,fxx,fd=jets(x,d)
        x=mid(x-fx/fxx)
        d=mid(d-f/fd)
    _,_,xx,p=jets(x,d)
    return slope,x,d,mid(-xx/(2*p))


def envelope(obj,omega,initial,rn,rs,epsilon):
    slope,x,d,curvature=proposed(obj,omega,initial)
    z=mid(x*rn)
    w=mid(x*rs)
    l,r=x-w,x+w
    # Trial coefficients include some room for skewness.
    p=lower(slope*(1-3*rn))
    q=upper(slope*(1+rn/4))
    u=lower(curvature*(1-pt("1.25")*rs))
    v=upper(curvature*(1+pt("1.25")*rs))
    low=d-epsilon
    high=d+epsilon
    demand(0<z.lo<l.lo<r.hi<X.lo and p.lo>0 and u.lo>0 and
           (omega*K0).lo>=MLOW.hi,"well placement")
    # A deterministic guard in the two gaps separates the cores from one another.
    normal=lower(p*z)
    ordered=lower(u*w*w)
    baseline=I(min(0,low.lo))
    gap=lower((I(min(normal.lo,(ordered+low).lo))-baseline)*pt(".99")+baseline)
    demand(gap.lo>baseline.hi and gap.hi<FAR.lo,"inter-well barrier")
    nl=obj.level(omega,ZERO,p,ZERO)[0]
    nu=obj.level(omega,ZERO,q,ZERO)[1]
    sl=obj.level(omega,low+u*x*x,-2*u*x,u)[0]
    su=obj.level(omega,high+v*x*x,-2*v*x,v)[1]
    out=obj.level(omega,gap,ZERO,ZERO)[0]
    leaves=[prove(nl,ZERO,z,1),prove(nu,ZERO,z,-1),
            prove(sl,l,r,1),prove(su,l,r,-1),
            prove(out,z,l,1),prove(out,r,X,1)]
    return dict(normal=[z,p,q],ordered=[x,w,u,v],energy=I(low.lo,high.hi),
                slope=slope,curvature=curvature,gap=gap,leaves=leaves)


def encode(obj):
    if isinstance(obj,I):
        return obj.pair()
    if isinstance(obj,dict):
        return {k:encode(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):
        return [encode(v) for v in obj]
    return obj


def ln(y):
    demand(y.lo>0,"positive logarithm")
    if y.lo>2*S:
        return 2*ln(y.sqrt())
    if y.hi*2<S:
        return -ln(1/y)
    z=(y-1)/(y+1)
    t=z*z
    demand(t.hi*4<S,"logarithm range")
    s=ONE/117
    for i in range(57,-1,-1):
        s=ONE/(2*i+1)+s*t
    return 2*z*s+pm(2*power(I(z.mag()),119)/119/(1-t))


def reference(b):
    """Zero field spin pressure log(lambda_0) and internal energy per site."""
    u=D/2
    y=u*b
    s=(y.exp()-(-y).exp())/2
    c=(y.exp()+(-y).exp())/2
    e=(-pt(".8")*b).exp()
    v=(s*s+e).sqrt()
    p=b/5+ln(c+v)
    energy=-pt(".2")-(u*s+(s*c*u-pt(".4")*e)/v)/(c+v)
    return p,energy


def expminus(a):
    demand(a.lo>=0,"decay rate")
    q=(I(-min(a.lo,128*S))/4).exp()
    return upper(q*q*q*q)


def tails(t,omega,row,n):
    """N-independent bounds on the subextensive logarithm, valid for N>=n."""
    b=t.inv()
    far=FAR-pt("1e-50")
    demand(n>=10000 and t.hi-t.lo<scaled("1e-50"),"temperature placement")
    m=gauge(b,G,n,D,omega=omega,cap=pt(".0001"))
    pref=omega.sqrt()/(1-(-omega*b).exp())
    x,w,u,v=row["ordered"]
    z,p,q=row["normal"]
    d=row["energy"]
    gap=row["gap"]
    demand(d.sign(),"ambiguous lower well")
    ordered=d.hi<0
    lead=d if ordered else ZERO
    rates=[-d if ordered else d,gap-lead,far-lead]
    demand(min(v.lo for v in rates)>0,"barriers")
    nroot=2*(b*n/PI).sqrt()
    fixed=(H1-H0)+1/(n*b*SLOPE)
    demand((I(min(rates[1].lo,rates[2].lo))*b*n).lo>S,"tail monotonicity")
    middle=nroot*H0*expminus(n*b*rates[1])
    wide=nroot*TR*fixed*expminus(n*b*rates[2])
    nl=(1-expminus(n*b*q*z))/q.sqrt()
    nu=1/p.sqrt()
    sl=(1-expminus(n*b*v*w*w))/(v*(x+w)).sqrt()
    su=1/(u*(x-w)).sqrt()
    main=(sl,su,nu) if ordered else (nl,nu,su)
    other=main[2]*expminus(n*b*rates[0])
    scale=(NEAR*(main[1]+other+middle)+wide)/main[0]
    l=lower(ln(pref*main[0]))
    r=upper(ln(pref*main[0]*scale*(m["factor"]+m["free"]*m["bad"])))
    demand(main[0].lo>0 and l.lo<=r.hi,"nonzero mass")
    return dict(ordered=ordered,price=-b*lead,const=I(l.lo,r.hi),factor=m["factor"],
                leak=upper((m["factor"]*(NEAR*(other+middle)+wide)/main[0])+
                           m["free"]*m["bad"]),var=m["variance"],tail=middle,far=wide)


def chamber(model,t,omega,initial,edge):
    rn,rs=((pt(".00045"),pt(".009")) if edge=="entry" else
           (pt(".0006"),pt(".02")))
    # Reuse an independent outer certificate for the midpoint temperature.
    obj=Static(model,t,initial)
    test=outer(mid(t))
    env=envelope(obj,omega,initial,rn,rs,pt("1e-18"))
    return dict(T=t,omega=omega,tail=test,well=env)


def bound(records,n):
    return [tails(a["T"],a["omega"],a["well"],n) for a in records]
