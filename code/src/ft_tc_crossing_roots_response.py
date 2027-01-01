"""Static inequalities for dynamical corrections on an Ising ring.

Kubo-response conventions are in finite-t-crossing-scaling-response.md.
The comparison uses two independent classes of ferromagnetic interactions,
products of X or products of Z.
"""
from ft_tc_enclosure import I,ONE,S
from ft_tc_crossing_roots_gauge import pt,PI,sinhc
from ft_tc_open_trace import demand


def sinh(v):
    return (v.exp()-(-v).exp())/2


def cosh(v):
    return (v.exp()+(-v).exp())/2


def pair_floor(b,gap,delta,j=pt(".2")):
    """Lower bounds after deleting spatial couplings outside an isolated pair.

    b is beta, gap is an upper bound on |h| and delta is the full longitudinal
    splitting. Output entries are bounds; an interval encloses the bounding
    expression. Only the lower endpoints bound the original expectations.
    """
    demand(b.lo>0 and j.lo>0 and delta.lo>=0 and gap.hi>=0,"static parameters")
    h=I(gap.hi)
    d=delta/2
    k=(j*j+h*h).sqrt()
    zz=(sinh(b*j)+j/k*sinh(b*k))/(cosh(b*j)+cosh(b*k))
    s=(d*d+h*h/4).sqrt()
    z=d/s*sinh(b*s)/cosh(b*s) if s.lo>0 else I(0)
    return dict(zz=zz,z=z,first=2*j*zz+d*z)
