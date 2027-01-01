"""Compare the thermodynamic Binder coefficient and a finite periodic ring.

Uniform sign on [.16,.2138], then a derivative test through .214.
Only the prescribed normal-state point at Delta=.04482 and g=.427.
"""
import argparse
from pathlib import Path

from ft_tc_crossing_scaling_asymptotic import (
    SOURCES,PI,I,ONE,DELTA,COUPLING,Spin,estimate,monotonicity,
    demand,box,pt,upper,verified,provenance,write,THERMAL,OUT,
)
from ft_tc_crossing_fredholm import mid,fmt,power
from ft_tc_enclosure import quartic_box

CODE=(*SOURCES,"crossing_window")


def positive(T):
    """Positive static and physical quartic projections, i.e. negative NU."""
    center=mid(T)
    spin=Spin(T)
    m,raw=spin.evaluate(0)
    # Time-independent L4 = -beta*a4. Enclose its derivative over the cell.
    f=quartic_box(T,DELTA,axis="beta")
    der=(f.v+f.d/T)/(T*T)
    classical=-quartic_box(center,DELTA).v/center+der*(T-center)
    # The calibrated static stiffness is positive throughout by thermal.json.
    sigma=upper(ONE-COUPLING*spin.average(m)*T/2)
    demand(0<sigma.lo<ONE.lo and min(y.lo for y in m)>0 and spin.tail.lo>0 and raw.lo>0,
           "static bounds")
    nu=power(2*PI*T,2)
    e2=power(pt(".8")+DELTA,2)
    # The single-flip gaps are no larger than .8+Delta. Bound the first
    # nonzero Matsubara mode more sharply than the bare k^-2 envelope.
    epsilon=4*sigma/nu
    eta2=2*power(sigma/nu,2)*(power((nu+e2)/(1+nu+e2),2)+ONE/16+ONE/24)
    a=raw*eta2*(6+4*epsilon+epsilon*epsilon)
    mmax=I(max(z.hi for z in m))
    b=(4*spin.tail+3*ONE/2)*mmax*mmax*(2*eta2+eta2*eta2)
    return classical-(a+b)/16


def cover(T,rows,depth=0):
    value=positive(T)
    if value.lo>0:
        rows.append([*T.pair(),fmt(value.lo)])
    else:
        demand(depth<15,"cold separation")
        j=mid(T)
        cover(I(T.lo,j.lo),rows,depth+1)
        cover(I(j.hi,T.hi),rows,depth+1)


def rectangles(l,h,n):
    a,b=pt(l).lo,pt(h).hi
    return [I(a+(b-a)*i//n,a+(b-a)*(i+1)//n) for i in range(n)]


def run(snapshots):
    earlier=verified(OUT)
    thermo=verified(THERMAL)
    demand(box(thermo["delta"]).pair()==DELTA.pair() and
           not (box(thermo["cost"])-ONE/(2*COUPLING)).sign() and
           pt(thermo["upper_beta"]).lo>=pt("6.25").lo,"single well")
    cold=[]
    for T in rectangles(".16",".2138",538):
        cover(T,cold)
        if len(cold)%200==0: print('panels',len(cold),T.pair(),flush=True)
    demand(cold[0][0]=="0.16" and cold[-1][1]=="0.2138" and all(
           a[1]==b[0] for a,b in zip(cold,cold[1:])),"cold interval")
    warm=[]
    for T in rectangles(".2138",".214",20):
        d=monotonicity(T)
        demand(box(d["dynamic_slope"]).hi<0 and box(d["static_slope"]).hi<0,
               "terminal slopes")
        warm.append(d)
    rows=[]
    files=[THERMAL,OUT]
    for point in sorted(snapshots.glob("n750-t*.json")):
        snap=verified(point)["station"]
        files.append(point)
        t=box(snap["T"])
        demand(snap["N"]==750 and box(snap["delta"]).pair()==DELTA.pair()
               and box(snap["g"]).pair()==pt(".427").pair(),"snapshot")
        data=estimate(t)
        rows.append(dict(T=t.pair(),U=snap["proof"]["U"],coefficient=data["physical_NU"],
                         static=data["static_NU"],a4=data["a4"]))
    by_t={r["T"][0]:r for r in rows}
    for t in ("0.19","0.2"):
        z=by_t[t]
        demand(box(z["U"]).lo>0>box(z["coefficient"]).hi,"sign reversal")
    demand(box(by_t["0.175"]["U"]).hi<0 and len(rows)==8,"finite window")
    print("cells",len(cold),len(warm),"dynamic root",earlier["dynamic_root"])
    return dict(**provenance(CODE,files),passed=True,cold=cold,warm=warm,rows=rows,
                critical=earlier["dynamic_root"],static=earlier["static_root"],
                scope="Leading NU sign over [.16,.214]. Finite sizes have no root count.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
