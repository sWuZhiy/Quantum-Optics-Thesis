"""A modewise gauge bound on the complete oscillator partition function.

All estimates hold for a ring of at least n sites at every constant transverse
field. The upper measure is a positive Gaussian mixture plus a remainder of
total mass free*bad times the static integral. The latter is only a total-mass
bound, not a sub-Gaussian estimate for unbounded observables.
"""
from ft_tc_enclosure import I, ONE, S, scaled
from ft_tc_open_trace import demand

PI=I(scaled("3.14159265358979323846264338327950288419716939937510"),
     scaled("3.14159265358979323846264338327950288419716939937511"))


def pt(s):
    return I(scaled(s))


def sinhc(u):
    return (u.exp()-(-u).exp())/(2*u)


def coth(u):
    v=(2*u).exp()
    return (v+1)/(v-1)


def jw(n):
    demand(type(n) is int and n>=3,"ring length")
    a=4/(PI*(1-PI*PI/(6*n*n)))
    return I(min(a.hi,(2*ONE).sqrt().hi))


def bad_bound(b,g,n,omega,lam2,cap):
    # Variances of the gauge primitive and its derivative on the *free* bridge.
    k=64
    h=2*PI/b
    h2=h*h
    den=[1/(j*j*h2+lam2) for j in range(1,k+1)]
    q=16*g*g*omega/b/n
    v=q*(sum(y*y for y in den)+I(0,(1/(h2*h2)/(3*k**3)).hi))
    w=q*(sum((j*j*h2)*y*y for j,y in enumerate(den,1))+I(0,(1/h2/k).hi))
    rate=cap*cap/(2*v)
    # Capping the exponent keeps the scalar interval kernel in its domain.
    q0=(I(-min(rate.lo,128*S))/4).exp()
    hi=(1+b/PI*(w/v).sqrt())*q0*q0*q0*q0
    return dict(var_y=v,var_dy=w,bad=I(0,min(S,hi.hi)))


def gauge(b,g,n,delta,omega=ONE,cap=pt(".12")):
    """Inputs are intervals except n (int). J=-.2, beta=b, |Y|<=cap.

    'bad' bounds the free-bridge probability alone. For total mass, multiply
    it by 'free', then add 'factor'. All constants use real q=(a+a*)/sqrt(2).
    """
    demand(min(b.lo,g.lo,omega.lo,cap.lo)>0 and delta.lo>=0,"positive scales")
    norm=jw(n)
    u,v=sinhc(cap/2),sinhc(cap)
    a=delta*u*u/4+pt(".2")*norm*v*v
    lam2=16*g*g*a/omega
    lam=lam2.sqrt()
    radius=(lam2+omega*omega).sqrt()
    t,y,z=b*omega/2,b*lam/2,b*radius/2
    free=sinhc(t)
    factor=free*sinhc(y)/sinhc(z)
    origin=(radius*coth(z)-lam*coth(y))/(2*omega)
    variance=origin+2*omega*lam2/(radius*radius)*(b/8-1/coth(z/2)/(2*radius))
    base=coth(t)/2-1/(b*omega)
    return dict(jw=norm,alpha=a,lambda2=lam2,origin=origin,variance=variance,
                base=base,factor=factor,free=free,
                **bad_bound(b,g,n,omega,lam2,cap))
