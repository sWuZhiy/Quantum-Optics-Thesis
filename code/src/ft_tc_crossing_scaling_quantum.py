"""Two-temperature finite-N quantum bounds at a rational tuned crossing.

All large powers of N enter through analytic inequalities. The active
computations are interval arithmetic on the intensive transfer response.
For the proof including bridge tails and secant transfer see
manuscript/theory/finite-t-crossing-scaling-quantum.md.
"""
import argparse
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_scaling import (
    pt,pm,span,mid,power,packed,width,FOLD,CHART,FOLDER,
    Section,Chart,B,D,IND,JET,symmetric_tail,tail_prefactor,BR)
from ft_tc_crossing_scaling_chart import analytic_disk
from ft_tc_crossing_scaling_region import REGION,verify_region,CUT
from ft_tc_crossing_scaling_sections import SCRIPTS,find_root,cost
from ft_tc_crossing_scaling_tuned import TUNED
from ft_tc_enclosure import I, ONE, S, ZERO, fmt, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

QUANTUM=FOLDER/"quantum.json"
# Working scale s, requested half-window ratio, secant in beta and omega.
WINDOW,STEP=pt(".042342"),pt("1e-58")
BRIDGE=22
CORE=6
# Bounds for derivative errors after dividing by the jump.
SLACK=pt("1e-8")
TAIL=pt("1e-40")


class Horner(Section):
    def jet(self,p=0,q=0):
        if (p,q) in self._jets:
            return self._jets[p,q]
        u=self.beta-B
        v=self.d-D
        def evaluate(row,tail):
            value=ZERO
            for i in range(JET-p-q,-1,-1):
                w=ZERO
                for j in range(JET-p-q-i,-1,-1):
                    w=v*w+I(*row[IND[i,j]])
                value=u*value+w
            return value+symmetric_tail(tail,self.q,JET+1-p-q)
        self._jets[p,q]=[evaluate(row,a) for row,a in
                         zip(self.tables[p,q],tail_prefactor(p,q),strict=True)]
        return self._jets[p,q]

class Tight(Chart):
    @lru_cache(maxsize=64)
    def _at(self,a,b,c,d):
        return Horner(I(a,b),I(c,d),self.tables)


def spectral():
    # The same argument holds for a time-dependent field of sup norm .18.
    p={k:box(v) for k,v in analytic_disk().items()}
    c,g,r,q=p["center"],p["gap"],p["radius"],p["effective"]
    demand((c-g+q).hi<(c-r).lo and (c-r).hi<scaled(".92") and
           (c-q).lo>scaled(".94") and ((c-r)/(c-q)).hi<scaled(".98")
           and (r/(c-r)).hi<scaled(".2"),"spectral margin")
    demand(scaled(".18")**2<=scaled(".033")*S,"dynamic radius")
    # For complex beta and omega within .01 of the auxiliary points.
    max_amp=8*pt("4.7")*pt("1.02")*power(pt(".43"),2)
    demand(max_amp.hi<8*S,"bridge variance")
    # |ln lambda(h+eta)-ln lambda(h)| times N <= 2*.2*8*L^2/.1^2.
    correction=2*pt(".2")*8*BRIDGE**2/power(pt(".1"),2)
    hgrad=2*pt(".2")*8*BRIDGE**2/(power(pt(".09"),2)*pt(".05"))
    demand((correction/pt(".01")).hi<10**8*S and hgrad.hi<10**7*S,
           "bridge derivative")
    return packed(radius=r,ratio=(c-r)/(c-q),log_bound=r/(c-r),
                  variance=max_amp,correction=correction,hgrad=hgrad)


def moving_factor(h):
    """Uniform good-bridge comparison to the common factor at zero field."""
    u=h/pt(".09")
    v=pt("1e-18")
    nv2=8*BRIDGE**2/power(pt(".09"),2)
    demand(u.hi<scaled(".001") and (nv2/(10**45)).hi<power(v,2).lo,"mixed disk")
    # No term linear in the centered forcing. No terms of odd total degree.
    return pt(".2")*nv2*u*(u+v)/((1-u)*(1-v))


def protocol(data,sref):
    data.chart=Tight()
    k=data.constants
    v=verified(TUNED)["cases"]["quadratic"]
    demand(v["p"]==2,"quadratic path")
    l,q=map(box,v["terms"])
    d=mid(data.d+sref*(l+sref*q))
    request=data.change(d)-sref
    g=mid(data.at(request,d).g)
    m=cost(g)
    turn=data.turn(d)
    t=find_root(data,d,turn,m,-1)
    start=data.at(t,d)
    b=k["B_first"]
    eps=start.mt/b
    x=start.x
    jump=m*x
    heat=start.Q
    demand(start.s.F.hi<0 and eps.lo>0 and g.hi<scaled(".43")
           and jump.lo>scaled("1e-12") and heat.lo>scaled("2e-36")
           and (eps/sref.sqrt()).lo>scaled("9e-19"),"coexistence scale")
    cold,hot=(mid(t+sign*WINDOW*eps) for sign in (-1,1))
    demand(cold.hi<t.lo and hot.lo>t.hi,"thermal window")
    return dict(sref=sref,d=d,g=g,m=m,t=t,b=b,eps=eps,x=x,jump=jump,heat=heat,
                T_cold=cold,T_hot=hot,cold=cold.inv(),hot=hot.inv())


def size(p,c):
    def val(key):
        return Fraction(mid(p[key]).lo,S)
    z=Fraction(c)*val("t")/(val("x")*val("b")*val("eps")**2)
    return z.numerator//z.denominator


def one(data,p,beta,counts,*,integrated=False):
    """Uniform output at beta, covering all beta and omega secants as well."""
    sref=p["sref"]
    n=I(counts[0]*S,counts[1]*S)
    demand(n.lo>=10**45*S and (n*p["heat"]).lo>10**18*S
           and (n*p["jump"]).lo>10**30*S,"size floor")
    # A shorter true secant (10^-80) is used for implicitly specified
    # couplings. Round the beta and omega domains *out* to one grid unit.
    step=I(1) if integrated else STEP
    b=beta+pm(step)
    om=ONE+pm(step)
    demand((b-B).mag()+scaled(".01")<=BR.lo and b.hi<scaled("4.69") and
           b.lo>4*S and BRIDGE==22 and CORE==6,"tails and complex neighborhood")
    t=b.inv()
    d,g,m=p["d"],p["g"],p["m"]
    top=data.at(t,d)
    r=top.x
    X=p["x"]
    eps=p["eps"]
    B1=p["b"]
    demand(top.s.F.hi<0 and r.lo>0,"positive response maximum")
    # Cost always exceeds alpha in these narrow windows; the whole
    # large-field range inherits a strict quadratic penalty.
    gap=om*m-top.s.alpha
    demand(gap.lo>scaled("4e-24"),"outer margin")
    w=eps/sref.sqrt()
    A=n*eps*eps*X*B1*b
    demand(w.lo>=scaled("1e-31") and (n*w*w).lo>8*BRIDGE**2*S,
           "bridge displacement relative to well width")
    if integrated:
        # The setting is m = M(t). Integrate M_T first, never subtract
        # two independent approximations to M. Restore omega displacement
        # only after scaling the interval by the full (integer) N.
        segment=data.at(span(p["t"],t),d)
        demand(segment.s.F.hi<0,"same phase sector")
        tau=t-p["t"]
        dm=n*tau*(p["M_T"]+segment.partial()*tau/2)
        perturb=I(-(-n.hi//10**80))
        K=b*X*(dm+pm(perturb)*m)
    else:
        K=n*b*X*(top.value-om*m)
    demand(A.lo>119*S and A.hi<145*S and K.mag()<7*S,"thermal weights")
    full=I(0,CUT.hi)
    C=-top.s.val(full,j=2)/2
    tail_A=A*9*r*r*C/(16*X*sref*B1)-2*I(K.mag())*w*w/X
    tail_B=2*I(K.mag())*r/X
    demand(tail_A.lo>15*S and tail_B.hi<16*S and CUT.lo==scaled(".0007"),
           "gaussian envelope")
    # For derivatives outside the local wells but inside the small-field box.
    coarse=top.s.val(full)
    coarse_t=top.s.val(full,t=1)
    demand(max(coarse.mag(),coarse_t.mag(),m.mag())<S,"tail observable")
    demand(top.s.val(full,j=1).mag()<S,"common bridge penalty")
    # Central |h|<=6w. Ordered ||h|-sqrt(r)|<=6w.
    z=pm(I(CORE*S))
    center=I(0,power(w*CORE,2).hi)
    outer_h=r.sqrt()+w*z
    outer=power(outer_h,2)
    demand(outer.hi<CUT.lo and outer.lo>center.hi and
           r.sqrt().lo>2*CORE*w.hi,"separate windows")
    bound=moving_factor(outer_h)
    # At zero field the bridge weight is <=1 by Holder and the local
    # penalty. Its conditional second moment of sup norm is <=4/.3.
    averaged=bound.exp()*bound*4/(pt(".3")*BRIDGE**2)
    factor=1+pm(averaged)
    # U = N beta D = a_i z^2 - k_i in each local coordinate.
    c0=-top.s.val(span(center,r),j=2)/2
    a0=A*c0*power(r-center,2)/(X*sref*B1)-K*w*w/X
    c1=-top.s.val(span(outer,r),j=2)/2
    G=(2*r.sqrt()+w*z)/sref.sqrt()
    shape=(outer/X)*c1*G*G/B1
    a1=A*shape
    k1=K*(outer/X)
    demand(a0.lo>30*S and a0.hi<60*S and a1.lo>120*S and a1.hi<220*S and k1.mag()<8*S,"wells")
    def mass(a,k):
        return k.exp()*factor*(1+I(-TAIL.hi,0))/a.sqrt()
    j0=mass(a0,ZERO)
    j1=mass(a1,k1)
    # Use the cancellation of the common N beta factor in the ratio
    # for a proof covering every integer in the requested N interval.
    m0=c0*power(r-center,2)/(X*sref*B1)-(K/A)*w*w/X
    p0=mass(m0,ZERO)
    p1=mass(shape,k1)
    prob=1/(1+p0/(2*p1))
    # Signed first moment in one ordered well. Opposite z signs paired.
    tr=t/p["t"]
    u1=outer/X
    u0=center/X
    slope=-tr*u1*top.s.val(span(outer,r),j=1,t=1)*G/B1
    demand(slope.lo>0,"ordered energy slope")
    # Pair signs of z at a fixed bridge. Common factors A and K*r/X
    # cancel before taking any interval hull.
    local=10**7*CORE*w+I(K.mag())*I(width(outer))/X
    delta=(2*local).exp()*I(slope.hi)*I(shape.hi)/I(shape.lo)-I(slope.lo)*(1-TAIL)
    odd=delta/(2*(pt("3.14")*a1).sqrt()*(1-TAIL))
    residual0=(a0*CORE**2)/(n*b*p["heat"])
    residual1=(a1*CORE**2+I(k1.mag()))/(n*b*p["heat"])
    energy0=tr*u0*top.s.val(center,t=1)/(B1*eps)+pm(residual0)
    energy1=tr*u1*top.mt/(B1*eps)+pm(residual1)+pm(odd)
    Y=(1-prob)*u0+prob*u1+pm(SLACK)
    U=(1-prob)*energy0+prob*energy1+pm(SLACK)
    return packed(beta=beta,T=t,A=A,K=K,penalty=gap,tail_A=tail_A,tail_B=tail_B,
                  x_max=r,width=w,C0=c0,C1=c1,a0=a0,a1=a1,k1=k1,dyn=bound,average=averaged,local=local,
                  scaled0=m0,scaled1=shape,
                  mass0=j0,mass1_each=j1,p=prob,odd=odd,E0=energy0,E1=energy1,Y=Y,U=U)


REQUESTS=(
    ("1e-9","130.7","132.1"),
    ("1e-10","131.37","131.41"),
    ("1e-11","131.386","131.389"),
    ("1e-12","131.387","131.388"),
)


def band(data,p,a,c,expected):
    counts=[size(p,z) for z in (a,c)]
    cold=one(data,p,p["cold"],counts)
    hot=one(data,p,p["hot"],counts)
    y,u=(box(hot[k])-box(cold[k]) for k in ("Y","U"))
    demand((y-1).mag()<scaled(".05") and
           ((u-1).mag()<scaled(".05") if expected else u.hi<scaled(".95")),
           "unresolved five percent threshold")
    def true_c(n):
        return n*p["eps"]*p["eps"]*p["x"]*p["b"]/p["t"]
    return dict(requested=[a,c],N=counts,lower_c=true_c(counts[0]).pair(),
                upper_c=true_c(counts[1]).pair(),cold=cold,hot=hot,Y=y.pair(),U=u.pair(),
                simultaneous=expected)


def run():
    check=spectral()
    data=verify_region()
    rows=[]
    for s,left,right in REQUESTS:
        p=protocol(data,pt(s))
        low=band(data,p,"120",left,False)
        high=band(data,p,right,"144",True)
        demand(low["N"][-1]<high["N"][0],"overlapping bands")
        rows.append(dict(parameters=packed(**p),below=low,above=high))
        print(s,low["N"][-1],high["N"][0],
              float(low["U"][1]),float(high["U"][0]),flush=True)
    return dict(**provenance((*SCRIPTS,"crossing_scaling_tuned",
                             "crossing_scaling_quantum"),(FOLD,CHART,REGION,TUNED)),
                passed=True,rows=rows,spectral=check,bridge=BRIDGE,core=CORE,
                **packed(secant=STEP,slack=SLACK,window=WINDOW,gaussian_tail=TAIL),
                scope="Full finite quantum equilibrium mean differences over all integers "
                      "in each N interval. T_cold,T_hot,d,g are rational. Y and U are "
                      "relative to the actual infinite-chain P,Q at that fixed d,g. "
                      "U subtracts the same-temperature zero-field spin background. "
                      "No assertion of monotonicity, no extrapolation outside the bands.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=QUANTUM)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
