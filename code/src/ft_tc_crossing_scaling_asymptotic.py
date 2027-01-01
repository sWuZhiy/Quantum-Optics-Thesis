"""Large-N approach of the ideal physical quadrature's Binder cumulant.

All Matsubara contributions through quadratic order in the nonzero-mode
covariance are enclosed, with explicit tails and nonlinear remainders.
The infinite-chain spin response comes from closed flip sectors at h=0.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product
from math import factorial
from pathlib import Path

from ft_tc_crossing_fredholm import (
    S,I,ONE,ZERO,pt,pm,exp,power,upper,lower,demand)
from ft_tc_crossing_roots_gauge import PI
from ft_tc_crossing_scaling import FOLDER,packed
from ft_tc_enclosure import quartic_box
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write

THERMAL=FOLDER.parent/"single"/"thermal.json"
OUT=FOLDER.parent/"quadrature"/"asymptotic.json"
DELTA=pt(".04482")
G=pt(".427")
COUPLING=8*G*G
COUNT=24
SOURCES=("crossing_scaling_asymptotic","crossing_fredholm","crossing_roots_gauge",
         "crossing_scaling","crossing_scaling_chart","crossing_scaling_rings",
         "enclosure","open_trace","upper_join","scale_field","global_report")


def real_kernel(T):
    """Divided differences on (real energy, integer Matsubara index) nodes."""
    beta=T.inv()
    h=2*PI*T

    @lru_cache(maxsize=None)
    def rec(nodes):
        if nodes[0]==nodes[-1]:
            e=I(nodes[0][0])
            k=len(nodes)-1
            # exp(-i beta * nu) is exactly one.
            return exp(-beta*e)*power(beta,k)/factorial(k),ZERO
        l,u=rec(nodes[:-1])
        r,v=rec(nodes[1:])
        x=I(nodes[-1][0]-nodes[0][0])
        y=h*(nodes[-1][1]-nodes[0][1])
        den=x*x+y*y
        demand(den.lo>0,"distinct complex nodes")
        return ((l-r)*x+(u-v)*y)/den,((u-v)*x-(l-r)*y)/den

    def polarized(nodes,freq):
        demand(sum(freq)==0 and len(freq)+1==len(nodes),"frequency conservation")
        z=tuple(sorted((e,sum(freq[:i])) for i,e in enumerate(nodes)))
        return rec(z)[0]

    def pair(nodes,k):
        if k==0:
            return polarized(nodes,[0]*(len(nodes)-1))
        total=ZERO
        for a,b in combinations(range(len(nodes)-1),2):
            f=[0]*(len(nodes)-1)
            f[a],f[b]=k,-k
            total+=polarized(nodes,f)
        return total
    return pair


class Spin:
    """Classical thermal path probabilities and the three local flip sectors."""
    def __init__(self,T):
        self.T=T
        b=T.inv()
        J=-pt(".2")
        u,v=[exp(-b*(J+s*DELTA/2)) for s in (-1,1)]
        w=exp(b*J)
        disc=((u-v)*(u-v)+4*w*w).sqrt()
        lam=(u+v+disc)/2
        p01,p10=1-u/lam,1-v/lam
        p=((u/lam,p01),(p10,v/lam))
        self.pi=(p10*lam/disc,p01*lam/disc)
        self.tail=self.pi[0]*self.pi[1]*lam/disc
        self.pair=real_kernel(T)
        self.two=[defaultdict(int),defaultdict(int)]
        self.four=defaultdict(int)

        def gap(l,s,r):
            return (1-2*s)*(2*J.lo*(2*l+2*r-2)+DELTA.lo)

        for l,s,t in product(range(2),repeat=3):
            a=gap(l,s,t)
            pr=p[l][s]*p[s][t]
            self.two[l][(0,a,0)]+=pr
            self.four[(0,a,0,a,0)]+=self.pi[l]*pr
            for r in range(2):
                c=gap(s,t,r)
                both=a+c+4*J.lo*(1-2*s)*(1-2*t)
                q=self.pi[l]*pr*p[t][r]
                self.four[(0,a,0,c,0)]+=2*q
                self.four[(0,a,both,c,0)]+=2*q
                self.four[(0,a,both,a,0)]+=q
                self.four[(0,c,both,c,0)]+=q

    def average(self,row):
        return sum(p*m for p,m in zip(self.pi,row,strict=True))

    def evaluate(self,k):
        def calc(d):
            return sum(w*self.pair(nodes,k) for nodes,w in d.items())
        return [calc(v) for v in self.two],calc(self.four)

    def quartic(self,m,U):
        return (U+self.tail*power(m[0]-m[1],2)-3*power(self.average(m),2)/2)/16


def estimate(T,count=COUNT):
    s=Spin(T)
    beta=T.inv()
    m,f=s.evaluate(0)
    chi=s.average(m)*T/2
    stiffness=1-COUPLING*chi
    demand(0<stiffness.lo<=stiffness.hi<S,"normal gap")
    v0=T/stiffness
    L0=s.quartic(m,f)
    static=quartic_box(T,DELTA).v
    demand((L0+beta*static).sign()==0,"static fourth response")
    weighted=m[:]
    partial=f
    coeff=[]
    ratio=beta/(2*PI)
    for k in range(1,count+1):
        a,u=s.evaluate(k)
        susceptibility=s.average(a)*T/2
        demand(0<susceptibility.lo<=susceptibility.hi<chi.lo,"spectral susceptibility")
        rv=stiffness/(1+power(2*k*PI*T,2)-COUPLING*susceptibility)
        coeff.append(rv)
        weighted=[x+2*rv*rv*y for x,y in zip(weighted,a,strict=True)]
        partial+=2*rv*rv*u
    v=stiffness*ratio*ratio
    tail2=upper(2*v*v/(3*count**3))
    l1=upper(2*(sum(coeff)+v/count))
    l2=upper(2*sum(t*t for t in coeff)+tail2)
    # Zero total frequency. Every cubic term has a pair i,j of equal signs.
    cubic=6*sum(a*b*coeff[i+j-1] for i,a in enumerate(coeff,1)
                for j,b in enumerate(coeff,1) if i+j<=count)
    cubic+=6*v*power(l1/2,2)/(count+1)**2
    cubic=upper(cubic)
    weighted=[x+pm(tail2*y) for x,y in zip(weighted,m,strict=True)]
    quartic=upper(l1*l1*l2)
    missed=upper(f*(6*tail2+4*cubic+quartic))
    L=s.quartic(weighted,partial+pm(missed))
    # The omitted positive modes lie between the empty-oscillator values
    # and those values plus 1/nu^4 for each mode.
    thermal=(1+exp(-beta))/(2*(1-exp(-beta)))
    base=thermal-T-2*T*sum(1/(1+power(2*k*PI*T,2)) for k in range(1,count+1))
    rem=I(0,(2*T*power(ratio,4)/(3*count**3)).hi)
    total=v0*(1+2*sum(coeff))+base+rem
    signal=total-thermal
    demand(signal.lo>0 and total.lo>v0.lo,"dressed excess")
    leading=-8*COUPLING*COUPLING*power(v0,4)*L/(total*total)
    static_leading=-8*COUPLING*COUPLING*v0*v0*L0
    return packed(T=T,chi=chi,stiffness=stiffness,a4=static,projection_static=L0,
                  projection_dynamic=L,nonzero_sum_upper=l1,nonzero_l2_squared_upper=l2,
                  cubic_sum_upper=cubic,quartic_sum_upper=quartic,pair_tail_upper=tail2,
                  U_sector_error_upper=missed,centroid_variance=v0,physical_variance=total,
                  empty_variance=thermal,excess_variance=signal,static_NU=static_leading,
                  physical_NU=leading,N_apparent_jump=3*signal/2)

def monotonicity(T):
    """Derivative comparison on a narrow uniform window, including all modes."""
    from ft_tc_enclosure import Jet
    beta=T.inv()
    b=Jet(beta,ONE)
    J=-pt(".2")
    u,v=[(-b*(J+s*DELTA/2)).exp() for s in (-1,1)]
    w=(b*J).exp()
    disc=((u-v)*(u-v)+4*w*w).sqrt()
    lam=(u+v+disc)/2
    p01,p10=1-u/lam,1-v/lam
    p=((u/lam,p01),(p10,v/lam))
    pi=(p10*lam/disc,p01*lam/disc)
    tail=pi[0]*pi[1]*lam/disc

    def slope(x):
        demand(x.v.lo>0,"positive classical weight")
        return I((x.d*beta*beta/x.v).mag())

    K=zero_slope=slope(tail)
    chi=Jet(ZERO)
    for l,s,t,r in product(range(2),repeat=4):
        a=(1-2*s)*(2*J*(2*l+2*t-2)+DELTA)
        z=p[l][s]*p[s][t]
        m=pi[l]*z
        pr=m*p[t][r]
        if r==0:
            chi+=m*(1-(-b*a).exp())/(4*a)
        rate=max(slope(q).hi for q in (z,m,pr))
        # At fixed unit times an ordered integral has b^l times one
        # Boltzmann factor, with l<=4 and absolute relative energy <3.
        K=I(max(K.hi,rate+(4*beta+3*beta*beta).hi))
    sigma=1-COUPLING*chi
    demand(sigma.v.lo>0,"stable covariance")
    # |chi_n'| <= (K+beta) chi_0. The explicit factor T accounts for beta.
    nu=power(2*PI*T,2)
    R=slope(sigma)+2*beta+COUPLING*(K+beta)*chi.v/nu
    epsilon=4*sigma.v/nu
    eta2=8*power(sigma.v/nu,2)/3
    spin=Spin(T)
    m,U=spin.evaluate(0)
    mmax=I(max(v.hi for v in m))
    part=(K+4*R)*U*eta2*(6+4*epsilon+epsilon*epsilon)
    pair=(3*K+4*R)*(4*tail.v+3*ONE/2)*mmax*mmax*(2*eta2+eta2*eta2)
    change=upper((part+pair)/16)
    a4=quartic_box(T,DELTA,axis="beta")
    Lprime=beta*beta*(a4.v+beta*a4.d)
    both=Lprime+pm(change)
    demand(both.hi<0,"strict decrease of both projections")
    return packed(T=T,static_slope=Lprime,dynamic_slope=both,
                  change_upper=change,K=K,R=R,tail_log_slope=zero_slope,
                  epsilon=epsilon,eta2=eta2,max_pair=mmax,sum_four=U,
                  chi=chi.v,stiffness=sigma.v)


def run():
    data=verified(THERMAL)
    demand(data["passed"] and box(data["delta"]).pair()==DELTA.pair() and
           not (box(data["cost"])-1/(16*G*G)).sign() and
           pt(data["upper_beta"]).lo>=pt("6.25").lo,"normal interval")
    cold,hot=estimate(pt(".16")),estimate(pt(".214"))
    demand(box(cold["physical_NU"]).hi<0<box(hot["physical_NU"]).lo,"asymptotic signs")
    window=monotonicity(I(pt(".213899").lo,pt(".213900").hi))
    dl,dh=pt(".213899168"),pt(".213899183")
    sl,sh=pt(".2138993080"),pt(".2138993081")
    left,right,opposite=map(estimate,(dl,dh,pt(".21389925")))
    qa,qb=[quartic_box(T,DELTA).v for T in (sl,sh)]
    demand(box(left["physical_NU"]).hi<0<box(right["physical_NU"]).lo and
           box(opposite["static_NU"]).hi<0<box(opposite["physical_NU"]).lo and
           qa.hi<0<qb.lo and dl.lo<dh.lo<sl.lo<sh.lo,"disjoint root brackets")
    return dict(**provenance(SOURCES,(THERMAL,)),delta=DELTA.pair(),g=G.pair(),
                passed=True,modes=COUNT,cold=cold,hot=hot,window=window,
                left=left,right=right,opposite=opposite,
                **packed(dynamic_root=I(dl.lo,dh.hi),static_root=I(sl.lo,sh.hi),
                         static_left=qa,static_right=qb,
                         separation=I(sl.lo-dh.hi,sh.hi-dl.lo)),
                scope="Asymptotic coefficients for the single-time equilibrium "
                      "quadrature in the strictly normal region. The two roots "
                      "are unique in window only. No onset or finite-N threshold.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=OUT)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run()
    write(args.output,result)
    print("NU",*[result[k]["physical_NU"] for k in ("cold","hot","opposite")])
    print("bracket",result["dynamic_root"],result["static_root"])
