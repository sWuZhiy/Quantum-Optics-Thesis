"""Extend the verified two-temperature readout to every larger integer N.

The ordered moment is controlled by integration by parts in the outer
well. It stays useful when the exponent grows without bound.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling import (
    pt,pm,packed,span,power,width,FOLD,CHART,FOLDER)
from ft_tc_crossing_scaling_region import REGION,verify_region
from ft_tc_crossing_scaling_sections import SCRIPTS
from ft_tc_crossing_scaling_tuned import TUNED
from ft_tc_crossing_scaling_quantum import (
    QUANTUM,Tight,SLACK,TAIL,CORE,one,spectral)
from ft_tc_crossing_scaling_signed import SIGNED
from ft_tc_enclosure import I, S, scaled
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified,box

FUTURE=FOLDER/"sufficient.json"


def all_larger(data,p,beta,n,implicit):
    # All quantities without an explicit N ratio are taken at the last
    # integer in the previous upper band, then used for N/n >= 1.
    v=one(data,p,beta,[n,n],integrated=implicit)
    a={k:box(value) for k,value in v.items()}
    k=a["K"]
    sign=k.sign()
    demand(sign and a["dyn"].hi<scaled(".1") and a["average"].hi<scaled(".01"),
           "weight orientation and bridge")
    prob=I(a["p"].lo,S) if sign==1 else I(0,a["p"].hi)
    w,X,r,t=a["width"],p["x"],a["x_max"],a["T"]
    sec=data.station(t,p["d"])
    u=pm(I(CORE*S))
    h=r.sqrt()+w*u
    dx=(2*r.sqrt()+w*u)*w*u
    x=power(h,2)
    G=(2*r.sqrt()+w*u)/p["sref"].sqrt()
    interval=span(r,x)
    H=-sec.val(interval,j=2)
    # U'(z)=(N/n)[C*L(z)*z-V(z)]. C>0 is independent of z.
    # The integration-by-parts error for each boundary is < TAIL/2.
    V=2*h*w*k/X
    L=2*h*G*(H*x+H*dx/2)
    C=n*t.inv()*w*p["eps"]
    demand(min(L.lo,C.lo)>0,"restoring slope")
    d=I(V.mag())+10**7*w+TAIL
    mean=d/(C*L)+CORE*I(width(L))/L
    tr=t/p["t"]
    X0=I(0,power(w*CORE,2).hi)
    S1=-tr*(x/X)*sec.val(interval,j=1,t=1)*G/p["b"]
    odd=I(S1.mag())*mean+CORE*I(width(S1))
    # Terms involving D from one() are bounded for every larger
    # integer, since both U and N in D=U/(N*beta) scale by the same factor.
    # Recompute E1 without retaining the old odd-moment estimate.
    base=tr*(x/X)*data.at(t,p["d"]).mt/(p["b"]*p["eps"])
    energy_res=(a["a1"]*CORE**2+I(a["k1"].mag()))/(n*t.inv()*p["heat"])
    energy1=base+pm(energy_res)+pm(odd)
    y=(1-prob)*X0/X+prob*x/X+pm(SLACK)
    heat=(1-prob)*a["E0"]+prob*energy1+pm(SLACK)
    return packed(weight=k,p=prob,dyn=a["dyn"],V=V,L=L,C=C,
                  abs_mean_bound=mean,odd_bound=odd,E0=a["E0"],E1=energy1,Y=y,U=heat)


def check(data,row,implicit):
    p={k:box(v) for k,v in row["parameters"].items()}
    sign=p["M_T"].sign() if "M_T" in p else 1
    band=row["above"]
    demand(band["simultaneous"],"prior band must pass")
    n=band["N"][-1]
    cold=all_larger(data,p,p["cold"],n,implicit)
    hot=all_larger(data,p,p["hot"],n,implicit)
    y=sign*(box(hot["Y"])-box(cold["Y"]))
    u=box(hot["U"])-box(cold["U"])
    demand(max((y-1).mag(),(u-1).mag())<scaled(".05"),"unbounded integer extension")
    return dict(sref=row["parameters"]["sref"],orientation=sign,N0=band["N"][0],
                join=n,cold=cold,hot=hot,Y_oriented=y.pair(),U=u.pair())


def run():
    data=verify_region()
    data.chart=Tight()
    original,signed=verified(QUANTUM),verified(SIGNED)
    demand(original["passed"] and signed["passed"] and original["spectral"]==spectral(),
           "quantum prerequisites")
    groups={"quadratic":[check(data,row,False) for row in original["rows"]]}
    for name,case in signed["cases"].items():
        groups[name]=[check(data,row,case["implicit"]) for row in case["rows"]]
    return dict(**provenance((*SCRIPTS,"crossing_scaling_tuned","crossing_scaling_quantum",
                       "crossing_scaling_signed","crossing_scaling_sufficient"),
                       (FOLD,CHART,REGION,TUNED,QUANTUM,SIGNED)),
                passed=True,groups=groups,
                scope="N0 suffices for every integer N>=N0 in the indicated two-temperature "
                      "protocol. Y and U in this table are only for N>=join. For N0 through "
                      "join the corresponding above band in the linked input is used.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=FUTURE)
    cli=parser.parse_args()
    if cli.output.exists():
        raise FileExistsError(cli.output)
    write(cli.output,run())
