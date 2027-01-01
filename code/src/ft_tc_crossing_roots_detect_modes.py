"""Sharper oscillator factors for a restricted static field region.

Use the same gauge on the complement, with a coarser uniform correction.
For the lower factor use the positive finite-ring Kubo response.
"""
from ft_tc_enclosure import I,ONE,S
from ft_tc_crossing_roots_gauge import pt,PI,sinhc,bad_bound,coth,jw
from ft_tc_crossing_roots_response import pair_floor,sinh,cosh
from ft_tc_crossing_scaling_response import third,response
from ft_tc_crossing_fredholm import power,lower,upper
from ft_tc_open_trace import demand

J=pt(".2")


def classical(u,v,n):
    """Upper bounds on magnetization and bond in a classical Ising ring."""
    demand(u.lo>=0 and v.lo>=0 and n>=5,"ferromagnetic chain")
    s,c=sinh(v),cosh(v)
    q=(-4*u).exp()
    b=(s*s+q).sqrt()
    r=upper((c-b)/(c+b))
    demand(0<=r.lo and r.hi<S,"subleading root")
    # rho^(N-1)/(1+rho^N) <= rho^min(n-1,256).
    bump=power(r,min(n-1,256))*4*q*c/(b*(b+c)*(b+c))
    mag=upper(s/b)
    pair=upper(1-2*q/(b*(b+c))+bump)
    return I(min(S,mag.hi)),I(min(S,pair.hi))


def factor(b,g,n,delta,field,omega=ONE,cap=pt(".004")):
    """Nonconstant-mode upper factor on |h|<=field, for every N>=n."""
    demand(b.lo>0 and n>=5 and field.lo>=0 and min(delta.lo,g.lo,omega.lo,cap.lo)>0,
           "upper controls")
    d=delta/2
    c=sinhc(cap)
    r=sinhc(cap/2)
    # Effective couplings at the largest allowed gauge primitive.
    z,zz=classical(b*J*(1+cap*cap*c*c),b*d*cosh(cap),n)
    u=b*J*cap*cap*c*c
    limit=upper(16*g*g/omega*(J*jw(n)*c*c+d*r*r/2))
    def comparison(a):
        # r'(s)=-a Y(s), hence any two points differ by at most b*a*cap/2.
        shift=field+b*a*cap/2
        _,xx=classical(u,b*shift/2,n)
        mass=J*(zz+xx)*c*c+d*z*r*r/2
        return xx,upper(16*g*g*mass/omega)
    a=limit
    for _ in range(6):
        _,a=comparison(a)
    a+=pt("1e-13")
    xx,e=comparison(a)
    demand(e.hi<=a.lo and limit.hi<=(2*a+4*PI*PI/(b*b)).lo,"gauge comparison")
    lam=a.sqrt()
    radius=(a+omega*omega).sqrt()
    t,y,v=b*omega/2,b*lam/2,b*radius/2
    free=sinhc(t)
    const=free*sinhc(y)/sinhc(v)
    origin=(radius*coth(v)-lam*coth(y))/(2*omega)
    var=origin+2*omega*a/(radius*radius)*(b/8-1/coth(v/2)/(2*radius))
    data=bad_bound(b,g,n,omega,a,cap)
    return dict(lambda2=a,free=free,factor=const,variance=var,zz=zz,z=z,xx=xx,
                limit=limit,**data)


def gain(b,g,n,delta,field,omega=ONE,conditioned=False):
    """Lower mass factor, optionally conditional on an exact bare displacement."""
    demand(n>=5 and g.lo>0 and omega.lo>0,"lower controls")
    stat=pair_floor(b,field,delta)
    m1=lower(stat["first"])
    u=upper(field)*b/2
    x=upper(sinh(u)/cosh(u))
    penalty=upper(third(m1,field,delta,zz=stat["zz"],X=x))
    base=coth(b*omega/2)/2-1/(b*omega)
    weights=[]
    for k in range(1,33):
        t=2*PI*k/b
        v=t*t
        w=omega/(v+omega*omega)
        if conditioned:
            w*=1-w/(b*base)
        weights.append((v,w))
    ratio=(8*g*g*response(m1,penalty,weights)).exp()
    return dict(factor=lower(ratio),penalty=penalty,base=base,x=x,**stat)
