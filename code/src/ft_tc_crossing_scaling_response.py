"""Kubo lower certificates for nonconstant imaginary-time oscillator modes.

Shared expressions. The static environmental inputs m1, zz are *lower*
bounds, while X bounds |<X_i>| from above. See the derivation and the
Pauli-word identities in finite-t-crossing-scaling-response.md.
"""
from ft_tc_enclosure import I,ONE,ZERO,S
from ft_tc_crossing_roots_gauge import pt,PI
from ft_tc_open_trace import demand


def third(m1,gap,delta,zz=ZERO,X=ONE,j=pt(".2")):
    """c*m1 + b for the spectral bound M3 <= c*M1 + b on N >= 5.

    If m1 is only a lower bound, use this *in* m1^2/(nu^2*m1+third).
    In that case third(m1,...) need not itself be an upper bound on M3.
    """
    u=delta/2
    demand(j.lo>0 and 0<=u.lo<=u.hi<=j.lo and m1.lo>=0 and
           0<=zz.lo<=S and gap.hi>=0 and X.hi>=0,"third moment arguments")
    c=16*j*j+12*u*u
    const=8*u*(4*j*j-u*u)+4*u*u*j
    amp=(1-I(zz.lo)*I(zz.lo)).sqrt()
    small=I(min(amp.hi,X.hi))
    return c*m1+const+I(gap.hi)*(8*j*j*amp+(24*j*j+12*u*j+2*u*u)*small)


def modes(beta,count,base=None):
    """Positive Matsubara modes at omega=1, with optional conditioning."""
    demand(beta.lo>0 and count>=1,"positive frequency range")
    out=[]
    for k in range(1,count+1):
        nu=2*k*PI/beta
        w=1/(1+nu*nu)
        if base is not None:
            w=w*(1-w/(beta*base))
        demand(w.lo>0,"conditional mode amplitude")
        out.append((nu*nu,w))
    return out


def response(m1,penalty,weights):
    """Multiply by 8 g^2 for the log gain at oscillator frequency one."""
    demand(m1.lo>0 and penalty.lo>=0,"positive spectral weights")
    return sum(w*m1*m1/(penalty+v*m1) for v,w in weights)
