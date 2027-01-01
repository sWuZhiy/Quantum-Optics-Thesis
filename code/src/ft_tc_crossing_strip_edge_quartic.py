"""Cold quartic through d=.4, without singular separate pole residues."""
from collections import Counter
from itertools import product
from math import prod

from ft_tc_crossing_strip_edge_local import EDGE
from ft_tc_enclosure import I, ONE, ZERO
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, power

BOND = point(".4")
T0 = point(".06")


def band(d=EDGE,only_edge=False):
    """0<T<=.06 via two different Boltzmann scales, or just T=.06."""
    demand(point(".3985").lo<=d.lo<=d.hi<=BOND.hi,"longitudinal interval")
    A = 2*BOND+d
    t = T0 if only_edge else I(0,T0.hi)

    def weight(e):
        demand(e.lo>=0,"offset")
        if not e.hi:
            return ONE
        z = (-e/T0).exp()
        return z if only_edge else I(0,z.hi)

    z3,z4,q = weight(3*d),weight(A),weight(d)
    ratio = weight(2*(BOND-d))
    f0 = (d-BOND)/(16*power(A,3)*(d+BOND))

    def ring(n):
        def label(x):
            shift = ((x<<1)&((1<<n)-1))|(x>>(n-1))
            return x.bit_count(),(x^shift).bit_count()
        names = [label(x) for x in range(1<<n)]
        def gap(y,x):
            return (y[0]-x[0])*d+(y[1]-x[1])*BOND
        first = (3,0) if n==3 else (1,2)
        # Only these two energies meet as d tends to .4.
        low,high = (n,0),(n-2,2)
        ground = (0,0)
        occ = {a:weight(gap(a,first)) for a in set(names) if a!=ground}
        Z = sum(occ[a] for a in names if a!=ground)
        c = {a:[ZERO,ZERO,ZERO] for a in set(names)}
        merged,count = ZERO,0
        for k in (2,4):
            base = ONE/(k*(1<<k))
            for flips in product(range(n),repeat=k):
                if any(i%2 for i in Counter(flips).values()):
                    continue
                for j in range(1<<n):
                    x,path = j,[]
                    for bit in flips:
                        path.append(names[x])
                        x ^= 1<<bit
                    demand(x==j,"closed ring")
                    paired = low in path and high in path
                    if paired:
                        others = [a for a in path if a not in (low,high)]
                        demand(k==4 and len(others)==2,"simple pair")
                        b,c0 = others
                        g1 = 1/(gap(b,low)*gap(c0,low))
                        g2 = 1/(gap(b,high)*gap(c0,high))
                        dd = -(gap(b,low)+gap(c0,high))*g1*g2
                        eps = 2*(BOND-d)
                        # T*(1-exp(-eps/T))/eps, continuously extended at 0.
                        u = (ratio if only_edge and not eps.hi else
                             T0*(1-ratio)/eps if only_edge and eps.lo>0 else I(0,ONE.hi))
                        merged += base*occ[low]*(u*g1+t*ratio*dd)
                        count += 1
                    for a,m in Counter(path).items():
                        if paired and a in (low,high):
                            continue
                        inv = [1/gap(b,a) for b in path if b!=a]
                        val = base*prod(inv)
                        if m==1:
                            c[a][k//2-1] += val
                        else:
                            demand(m==2 and k==4,"pole multiplicity")
                            c[a][1] -= val*sum(inv)
                            c[a][2] += val
        s0,t0 = n/(4*A),-n*f0
        w0 = s0*s0/2
        demand(count>0 and all(not (a-b).sign() for a,b in zip(c[ground],(s0,t0,w0))),
               "polarized calibration")
        a = sum(v*c[e][0] for e,v in occ.items())
        h = merged+sum(v*(c[e][2]+t*c[e][1]) for e,v in occ.items())
        z = z3 if n==3 else z4
        norm = 1+z*Z
        shift = (a-s0*Z)/norm
        phi = ((2*s0+z*shift)*shift/2-(h-(w0+t*t0)*Z)/norm)/n
        return shift/n,phi,count

    a3,y3,c3 = ring(3)
    a4,y4,c4 = ring(4)
    lam = (1+q+((1-q)*(1-q)+4*z4).sqrt())/2
    h = weight(2*BOND)
    r = q*(1-h)/(lam*lam)
    u,v = 1+power(r,3),1+power(r,4)
    B = u*v*((4-v)*u-(3-u)*v)/(2*power(1-r,3))
    factor = weight(3*d-2*BOND)
    lowratio = factor*(1-h)/(lam*lam)
    square = factor*power(lam,4)/power(1-h,2)
    scaled = y4+u*(r*y4-lowratio*y3)/(1-r)+B*square*power(ratio*a4-a3,2)
    # The scaled linear response (alpha - alpha0)/z4.
    k = 2/(1-q+((1-q)*(1-q)+4*z4).sqrt())
    l = 1+z4*k
    loss = 2*k+k*k+z4*(k*k+2*k*k*k)+z4*z4*power(k,4)
    C = 2*BOND-d
    s = (-1/A+2*k*(1-q)/d+k*k*q*q*(1-weight(C))/C-loss/A)/(4*l*l*(1+z4*k*k))
    demand(f0.hi<=0 and scaled.hi<0 and s.lo>0,"cold signs")
    return dict(d=d,F0=f0,scaled=scaled,Y3=y3,Y4=y4,B3=a3,B4=a4,
                pair3=c3*ONE,pair4=c4*ONE,S=s,z4=z4)
