"""True quadrature cumulants on the normal side of the thermal tangency.

Each certificate holds simultaneously at all integer sizes above a floor;
the comparison temperature varies with N.  No photon cutoff or static
replacement of the oscillator is used.
"""
import argparse
from pathlib import Path
from ft_tc_crossing_binder import CODES as INTEGRAL,generate,at
from ft_tc_crossing_scaling_region import Domain,CODES,CHART,REGION,FOLD
from ft_tc_crossing_scaling_necessary import global_margin
from ft_tc_crossing_scaling_quantum import spectral,BRIDGE
from ft_tc_crossing_fredholm import (S,I,ONE,ZERO,power,pt,mid,pm,exp,upper,lower,
                                     demand,fmt,scaled)
from ft_tc_upper_join import verified,box
from ft_tc_global_report import write
from ft_tc_scale_field import provenance

CODE=tuple(dict.fromkeys((*CODES,*INTEGRAL,"crossing_scaling_region",
           "crossing_scaling_quantum","crossing_scaling_necessary","crossing_readout")))
Y=pt("3.5")


def third(a):
    demand(0<a.lo<=a.hi<=8*S,"cube root")
    def find(y):
        p,q=0,3*S
        while p+1<q:
            mid=(p+q)//2
            if mid**3<=y*S*S:p=mid
            else:q=mid
        return p
    return I(find(a.lo),find(a.hi)+1)


def constants(domain):
    c=domain.constants
    a,b,f=c["B_cont"]/2,c["a6"],c["F_T"]
    k=third(domain.t/b)
    r=(domain.t/(a*k)).sqrt()
    q=f*k*k*r/(2*domain.t)
    demand(k.lo>S and k.hi<scaled("1.1") and q.hi<scaled(".88") and
           r.lo>0 and r.hi<scaled(".2"),"scales")
    return a,b,f,k,r,q


def bound(domain,n,t,target):
    demand(n in (10**24,10**30,10**36) and t.lo>=0 and t.hi<=3*S,"floors")
    eps={10**24:pt("1e-8"),10**30:pt("1e-10"),10**36:pt("1e-12")}[n]
    a,c,f,k,r,q=constants(domain)
    d=domain.d
    m=domain.constants["alpha"]
    # h = sqrt(k)*N^(-1/6)*y, T = T* - t*r*N^(-1/3).
    T=domain.t-I(0,(r*t*eps).hi)
    u=domain.station(T,d)
    cold=domain.station(I(T.lo,domain.t.hi),d)
    demand(T.lo>scaled(".2") and T.hi<scaled(".22") and m.lo>scaled(".34"),"parameters")
    aa=-cold.val(t=2)/2
    ff=-cold.val(j=1,t=1)
    cc=-cold.val(I(0,scaled(".0007")),j=2)/2
    # D >= (cc - ff^2/(4 aa)) x^3, normalized by T and k.
    penalty=power(k,3)*(cc-ff*ff/(4*aa))/T
    demand(aa.lo>0 and penalty.lo>scaled(".09"),"static sextic bound")
    keep=upper(k*eps*Y*Y)
    ce=-u.val(I(0,keep.hi),j=2)/2
    # Difference of exact N beta D and V on |y|<=3.5, all larger N.
    da=I((k*aa*r*r/T-ONE).mag())
    db=I((k*k*ff*r/T-2*q).mag())
    dc=I((power(k,3)*ce/T-ONE).mag())
    shift=upper(da*t*t*Y*Y+db*t*power(Y,4)+dc*power(Y,6))
    demand(shift.hi<scaled(".1"),"exponent accuracy")
    # Analytic bridge comparison. Bound E(exp(c ||Z||^2)-1) by 4c/(1-2c).
    h=keep.sqrt()
    z=h/pt(".09")
    v=(8*ONE/n).sqrt()*BRIDGE/pt(".09")
    lam=pt(".2")*8*z*(z+v)/(power(pt(".09"),2)*(1-z)*(1-v))
    demand(z.hi<scaled(".01") and v.hi<scaled("1e-7") and lam.hi<scaled(".01"),"bridge")
    dyn=4*lam/((1-2*lam)*pt(".3"))
    noise=upper(3*BRIDGE*eps)
    demand(noise.hi<scaled(".001") and BRIDGE==22 and keep.hi<scaled(".0007"),"shift")
    # Check the small-to-large field join for every T in this slice.
    margin=global_margin(dict(m=m,hot=T.inv(),cold=T.inv()))
    demand(pt('3.49').hi+noise.hi<Y.lo,'radius')
    # Discarded normalized half-line moments are below 1e-33. See proof.
    leak=pt("1e-33")
    sec=pt("1e-38")
    stats=[]
    for j,val in enumerate(target):
        dx=ZERO if not j else 2*j*noise*power(Y+noise,2*j-1)
        weight=(1+pm(dyn))*exp(pm(shift))*(1+pm(sec))
        stats.append(weight*(val+pm(leak))+pm(upper(weight)*dx*target[0])+pm(leak))
    u0,u1,u2=stats
    demand(min(w.lo for w in stats)>0,"raw moments")
    binder=1-u0*u2/(3*u1*u1)
    demand(binder.sign()==(1 if not t.lo else -1),"Binder sign")
    return dict(N_minimum_tested=n,offset=t.pair(),T_cover=T.pair(),
         exponent_difference=shift.pair(),cubic_lower=penalty.pair(),
         bridge_change=dyn.pair(),sample_shift=noise.pair(),
         moments=[w.pair() for w in stats],U=binder.pair(),static_margin=margin["D_floor"])


def run(path):
    record=verified(path)
    data=Domain()
    a,c,f,k,r,q=constants(data)
    q0=box(record["q"])
    demand(not (q-q0).sign() and (q-mid(q0)).mag()<scaled("1e-46"),"common curve")
    table=generate(mid(q0).lo)
    results=[]
    for t in (ZERO,3*ONE):
        v=[at(row,t)+pm(pt("1e-38")) for row in table]
        for n in (10**24,10**30,10**36):
            info=bound(data,n,t,v)
            results.append(info)
            print(n,fmt(t.lo),[float(x) for x in info["U"]],flush=True)
    return dict(**provenance(CODE,[REGION,CHART,FOLD,path]),passed=True,
           y_scale=k.sqrt().pair(),cold_scale=r.pair(),q=q.pair(),spectral=spectral(),
           limits=results,scope="True equilibrium quadrature moments at exact Delta*,g*, "
           "T=T*-r*t*N^(-1/3), for all integers N at or above each floor.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--limit",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    write(args.output,run(args.limit.resolve()))
