"""Nonzero Matsubara modes of the equilibrium ring, with outward rounding.

The oscillator coordinate is conditioned on its imaginary-time centroid.
All 'factor' endpoints refer to the Gaussian bridge reweighted by the bare
oscillator mass, divided by the infinite static-chain primary eigenvalue^N.
They include only bridges with |q-centroid| <= ZMAX at every time.
"""
from ft_tc_enclosure import I, ONE, S, ZERO, fmt
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power
from ft_tc_scaleup_bound_active import active
from ft_tc_strong_size_kernel import lo, hi, PI_ROOT, decay

ZMAX=20
K=20
MATS=32
PANELS=16
SLOP=point("1e-20")
RHO=point(".9")
D8=point(".8")


def envelope(d,beta,h):
    """m_D(h) plus its first three derivatives at a positive constant field."""
    w=(d*d+h*h).sqrt()
    a=beta/2
    p=((w-d)*a).exp()
    n=(-(w+d)*a).exp()
    dp=a*h/w
    dpp=a*d*d/(w*w*w)
    dppp=-3*dpp*h/(w*w)
    return (p+n-1, (p-n)*dp, (p+n)*dp*dp+(p-n)*dpp,
            (p-n)*(dp*dp*dp+dppp)+3*(p+n)*dp*dpp)


def majorants(d,beta,H):
    # For k>K, bound h-derivatives by positive series at H+.02.
    # Extra k^2/rho^2 covers the lambda derivatives used below.
    q=hi(envelope(d,beta,H+point(".02"))[0]/RHO)
    demand(q.hi<S//6,"tail convergence")
    tail=hi(750000*(K+2)*(K+2)*power(q,K+1)/(RHO*RHO*(1-2*q)))
    exact=active(d,beta,H)
    f=fh=fhh=f3=fk=fkk=a2=a3=ak2=tail
    for k in range(1,K+1):
        # At every time either the block is empty, or at least two walls
        # enclose its excitations (the two external neighbours are down).
        m,u,v,w=[hi(x) for x in envelope(d+D8/k,beta,H)]
        demand(min(m.lo,u.lo,v.lo,w.lo)>0,"activity derivatives")
        y=power(m,k)
        p2=k*power(m,k-1)*v
        p3=k*power(m,k-1)*w
        if k>1:
            p2+=k*(k-1)*power(m,k-2)*u*u
            p3+=3*k*(k-1)*power(m,k-2)*u*v
        if k>2:
            p3+=k*(k-1)*(k-2)*power(m,k-3)*u*u*u
        if k in exact:
            y=I(min(y.hi,exact[k][0].hi))
            p2=I(min(p2.hi,exact[k][2].hi))
        if k>2:
            a3+=p2
        if k>1:
            a2+=y
            ak2+=k*y
        mult=power(RHO,k).inv()
        f+=y*mult
        fk+=k*y*mult/RHO
        fkk+=k*(k+1)*y*mult/(RHO*RHO)
        fh+=p2*mult
        fhh+=k*p2*mult/RHO
        f3+=p3*mult
    demand(f.hi<S//20 and fk.hi<S//10,"isolated renewal root")
    return dict(f=hi(f),fk=hi(fk),fkk=hi(fkk),fhh=hi(fh),fhhk=hi(fhh),
                f3=hi(f3),a2=hi(a2),ak2=hi(ak2),a3=hi(a3))


def scalar_error(bounds,beta,eps):
    """Uniform error in the quadratic susceptibility units."""
    c=bounds["fhh"]/2
    # Shift the renewal root and then take its log.
    return hi(2/beta*(bounds["f3"]*eps/6+eps*eps*(
        bounds["fhhk"]*c/2+bounds["fkk"]*c*c/2+c*c/(2*RHO*RHO))))


def levels(d,beta,x):
    """A moving pair of levels for W_1, and an exchange-symmetric W_2."""
    A=d+D8
    C=A+d
    gap=(A*A+x).sqrt()
    e=(A-gap)/2
    a=(-beta*e).exp()
    b=(-beta*(e+gap)).exp()
    z=a+b-1
    single=[(gap*gap,(a-b)*A*A/(2*gap))]
    # r0 = lambda0/(x/2), evaluated by a continuous extension at x=0.
    # r2 = (lambda2-C)/(x/2).  No division by h at h=0.
    t=x/2
    r0,r2=I(-S,0),I(0,3*S)
    for _ in range(8):
        e0,e2=t*r0,C+t*r2
        r0=(e0-A-t/(e0-C)).inv()
        r2=(e2-A-t/e2).inv()
        demand(r0.lo>=-S and r0.hi<=0 and r2.lo>=0 and r2.hi<=3*S,
               "invariant tridiagonal brackets")
    e0,e2=t*r0,C+t*r2
    e1=A-t*(r0+r2)
    demand(e0.hi<e1.lo and e1.hi<e2.lo,"level ordering")
    a0=e0/(e0-C)
    a2=(t*r2)/e2
    a1=1/e1+1/(e1-C)
    norm=[1+t*r0*r0+a0*a0,1+t/(e1*e1)+t/((e1-C)*(e1-C)),1+t*r2*r2+a2*a2]
    # For V=sum X/2, record 2|<i|V|j>|^2 before normalisation.
    u01=1+a0+t*r0*a1
    u12=1+a2+t*r2*a1
    u02=(1+a0)*r2+(1+a2)*r0
    W=[(0,1,u01*u01),(1,2,u12*u12),(0,2,t*u02*u02)]
    vals=(e0,e1,e2)
    weights=[(-beta*e).exp() for e in vals]
    pair=[]
    for i,j,bare in W:
        gap=vals[j]-vals[i]
        pair.append((gap*gap,(weights[i]-weights[j])*gap*bare/(norm[i]*norm[j])))
    return z,single,pair


def response(levels,s):
    return sum((w/(v+s) for v,w in levels),ZERO)


def dynamic(d,beta,x,bounds):
    z,one,two=levels(d,beta,x)
    demand(z.lo>0,"positive A1")
    # lambda-1 <= z+sum_{k>=2} A_k. The denominator is lambda*(1-F_lambda).
    lam=I(S,(1+z+bounds["a2"]).hi)
    lam=I((1+z/lam).lo,lam.hi)
    denom=lam+z/lam+I(0,bounds["ak2"].hi)
    a3=bounds["a3"]/beta
    def fn(s):
        a=response(one,s)
        b=response(two,s)-2*a
        u=(a/lam+b/(lam*lam)+I(-a3.hi,a3.hi))/denom
        # positivity is a property of the complete susceptibility
        demand(u.hi>0,"inconsistent nonzero susceptibility")
        return I(max(0,u.lo),u.hi)
    return fn


def modes(delta,t,g,om,cut,N0,panels=PANELS,mats=MATS):
    """For every N >= N0, uniformly at x=h^2 in [0,cut].

    delta,t,g,om,cut use the outward fixed point I.  t, g, om may describe
    a whole family. 'pref' is the upper/centroid path-measure ratio.
    'bad' bounds the missing bridges in the global upper (relative to
    the static integral) and in the good-centroid lower at each point.
    """
    demand(delta.lo>0 and delta.hi<=S//2 and N0>=10**7 and mats>=4 and panels>0,
           "mode parameters")
    eps=hi((8*g*g/N0).sqrt()*ZMAX)
    H=hi(cut.sqrt()+eps)
    demand(H.hi<=9*S//100 and t.lo>0 and g.lo>0 and om.lo>0,"bridge envelope")
    beta=t.inv()
    bounds=majorants(delta,beta,H)
    err=scalar_error(bounds,beta,eps)
    c0=beta*om/(1-(-beta*om).exp())
    pref=hi((beta*om/2).exp()/c0)
    bad=hi(2*pref*decay(t*ZMAX*ZMAX/(2*om)))
    pi=PI_ROOT*PI_ROOT
    s=4*pi*pi*t*t
    gamma=8*g*g*om
    fsum=point("1.05")
    tail1=hi(gamma*(fsum/(s*s*3*mats**3)+err/(s*mats)))
    rem=hi(gamma*err/(s*mats))
    peak=hi(gamma*(fsum/(s*s*(mats+1)**4)+err/(s*(mats+1)**2)))
    demand(peak.hi<S//2 and (8*g*g*(fsum/(s*(mats+1)**2)+err)).hi<om.lo,
           "tail control")
    tail=I((-rem).exp().lo,(tail1/(1-peak)).exp().hi)
    rows=[]
    for i in range(panels):
        x=I((i*cut/panels).lo,((i+1)*cut/panels).hi)
        chi=dynamic(delta,beta,x,bounds)
        total=tail
        for n in range(1,mats+1):
            freq=s*n*n
            p=chi(freq)
            q=p+I(-err.hi,err.hi)
            demand((8*g*g*q).hi<om.lo,"bridge dominated by free path")
            total/=1-gamma*q/(freq+om*om)
        total=I((lo(total)*(1-SLOP)-bad).lo,(hi(total)*(1+SLOP)).hi)
        demand(total.lo>0,"retained bridge mass")
        rows.append(dict(x=x.pair(),factor=total.pair()))
    span=I(min(box(z["factor"]).lo for z in rows),max(box(z["factor"]).hi for z in rows))
    return dict(N0=N0,eps=fmt(eps.hi),H=fmt(H.hi),Zmax=ZMAX,panels=panels,mats=mats,
                t=t.pair(),omega=om.pair(),g=g.pair(),cut=cut.pair(),
                pref=fmt(pref.hi),bad=fmt(bad.hi),D_error=fmt(err.hi),tail=tail.pair(),
                factor=span.pair(),activity={k:fmt(v.hi) for k,v in bounds.items()},rows=rows)
