"""Complex beta domains for the scaled all-temperature Schur interpolation."""
from fractions import Fraction as F

from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_open_trace import XMAX, demand
from ft_tc_scale_field import point, power
from ft_tc_strong_window_nodes import settings
from ft_tc_upper_bounds import enclose, cos_lower, tail


def exp(x):
    n = x.mag()//(30*S)+1
    return power((x/n).exp(),n)


def square(x):
    return x*x


def ellipse(spec):
    rho = F(spec.rho)
    mid,r = spec.geometry()
    a = r*enclose((rho+1/rho)/2)
    b = r*enclose((rho-1/rho)/2)
    return I((mid-a).lo,(mid+a).hi),I(b.hi),I((mid+a).hi)


def angular(rect,d,imag,k):
    """Allow the negative real edge of the highest-temperature ellipse."""
    l,r = I(rect.lo),I(rect.hi)
    E = point(".4")+d/2
    v,w = (-l*d).exp(),(-l*E).exp()
    V,W = (-r*d).exp(),(-r*E).exp()
    ang = imag*d
    theta = 2*E*imag
    demand(theta.hi<point("1.5").lo,"phase")
    dist = I(max(0,S-v.hi))
    disc = square(dist)-square(v*ang)+4*square(W)*cos_lower(theta)
    demand(disc.lo>0,"real discriminant")
    lam = (1+V*cos_lower(ang)+disc.sqrt())/2
    gap = disc.sqrt()/(1+v+w)
    # ||Pi||_HS^2 = (1 + (|1-v|^2 + 4|w|^2)/|discriminant|)/2.
    diag = square(I(max((1-V).mag(),(1-v).mag())))+v*square(ang)
    proj = ((1+(diag+4*square(w))/disc)/2).sqrt()
    excess = I(max(-l.lo,0))
    norm = (excess*point(".6")).exp()/lam
    def J(a):
        return I(min(S,(1/(l*a)).hi)) if l.lo>0 else (excess*a).exp()
    z = square(k)*proj/(4*square(lam))*(J(2*E)+2*w*J(d)+square(v)*J(point(".8")-d))
    z = I(min(z.hi,(square(k)*proj*square(norm)/2).hi))
    return norm,I(gap.lo),z


def spectrum(spec):
    d = point(spec.label)
    real,imag,mod = ellipse(spec)
    k = point("3") if spec.mode=="hot" else mod
    if spec.mode in ("warm","hot"):
        m = 64
        edges = [real.lo+i*(real.hi-real.lo)//m for i in range(m+1)]
        out = [angular(I(i,j),d,imag,k) for i,j in zip(edges,edges[1:])]
        norm = I(max(v[0].hi for v in out))
        gap = I(min(v[1].lo for v in out))
        z = I(max(v[2].hi for v in out))
    else:
        lo = I(real.lo)
        w,v = (-lo*(point(".4")+d/2)).exp(),(-lo*d).exp()
        eta = point(".03")
        lam = 1-eta
        demand(lo.lo>0 and (eta*(lam-v)-w*w).lo>0,"isolated classical root")
        b = w/(lam-v)
        gap = (1-2*eta-v)/(1+eta)
        norm = lam.inv()
        J = 1/(lo*(point(".8")+d))
        demand(b.hi<S,"Perron ratio")
        z = square(k)*(J+2*b*w+square(b*v))/(4*square(lam)*(1-b*b))
    demand(0<norm.lo and 0<gap.lo and 0<z.lo,"spectral constants")
    return real,imag,mod,k,norm,gap,z


def limits(spec):
    real,imag,mod,k,B,gap,z = spectrum(spec)
    if spec.mode=="shift":
        q = point(".24")*mod
        qmin = point(".24")*I(real.lo)
        c = point(".19")*mod
    elif spec.mode=="root":
        qmin,q,c = point("2"),point("2"),ONE
    else:
        qmin,q,c = point("1.35"),point("1.35"),point(".65")
    def circle(R,u=ZERO):
        t = k*R.sqrt()/2
        m = (t.exp()+(-t).exp())/2-1
        b2,D = 4*m*B*B,2*m*B
        L = exp(z*R)*(1+u*R)
        theta = c*R
        W = 2*q*L+q*q*R+D*D/R
        C = square(L+theta)*(L+2*B)+(L+2*theta)*b2+D*b2
        G = W*C+2*q*square(D+theta)*b2
        return dict(W=W,shift=L+theta,trace=2*G,det=square(G))
    R = point(".01")
    Fmax = circle(R)["det"]/(square(2*qmin*R)*gap)
    u = ZERO
    if spec.mode=="shift":
        _,slope,off = settings(spec.label)
        u = slope*(Fmax+off*mod)
    end,schur = point(spec.end),point(spec.schur)
    demand(0<schur.lo<=schur.hi<end.lo<=end.hi<=XMAX*S,"real fields")
    R = schur+(point(".02") if spec.mode=="root" else ZERO)
    bounds = circle(R,u)
    if spec.mode=="root":
        # H(y)=(det G/y^2 - [y^2] det G)/y via Cauchy.
        bounds["H"] = bounds["det"]/(R*R*(R-schur))
    bounds["det"] = bounds["det"]/power(R,1 if spec.mode=="shift" else 2)
    bounds["ring"] = exp(3*z*end)*power(1+u*end,3)+8*power(B,3)*exp(3*k*end.sqrt()/2)
    M = I(max(v.hi for v in bounds.values()))
    half = spec.geometry()[1]
    def error(major,order=0):
        return enclose(tail(spec.n,F(spec.rho),F(major.hi,S),order))/power(half,order)
    errors = {"field":error(M)}
    for label,major in (("z",z),("f",Fmax)):
        for j in range(3):
            errors[label+str(j)] = error(major,j)
    return dict(real=real.pair(),imag=fmt(imag.hi),kappa=fmt(k.hi),norm=fmt(B.hi),
                gap=fmt(gap.lo),z=fmt(z.hi),f=fmt(Fmax.hi),u=fmt(u.hi),
                bounds={name:fmt(x.hi) for name,x in bounds.items()},
                errors={name:fmt(x.hi) for name,x in errors.items()})
