"""First remove x >= .08 at beta >= 12, then certify a stronger cap at beta >= 20."""
import argparse
from pathlib import Path
from fractions import Fraction as F
from ft_tc_descent_cold import (NAMES, BASE, interval, exponential, fmt, S, certify,
    ground6, ground_above, A, STOP, BASELINE, PAD, LOSS, BETA, provenance,
    contiguous, demand, write, LANES)
from ft_tc_upper_join import verified
from ft_tc_scale_field import box, scaled

FIELD = BASE/"field"
FAR = F(".08")
TOLL = F("1.10e-6")
EXTRA = F("3.2e-11")
MAT = (*NAMES,"descent_frost_cold","upper_join")


def guards():
    z = sum(n*exponential(-BETA*e) for i,n,e in LANES)
    gap = interval(BETA*TOLL)/(1+interval(BETA*TOLL))-z
    demand(gap.lo>0,"thermal far")
    frames = [certify(6,0,FAR,e,-6*BASELINE,i,delta=A)
              for i,e in [(1,F("1.07")),(7,F("1.35"))]]
    b = F(20)
    u = exponential(-b*(A+F(".8")))/(1-exponential(-b*A))
    s = (6*exponential(-b*F("1.07"))+57*exponential(-b*F("1.35")))/6
    demand((u+s).hi<interval(b*EXTRA).lo,"cold budget")
    return dict(checked=frames,outer=fmt(gap.lo),extreme=fmt(((u+s)/20).hi),
                heat=fmt((z/48).hi))


def run():
    files = [FIELD/"cold.json",FIELD/"witness.json"]
    info = provenance(MAT,files)
    a,b = map(verified,files)
    demand(a["passed"] and b["passed"] and b["temperatures"][0]==".12","witness")
    g = guards()
    rows = []
    for i,(row,test) in enumerate(zip(a["rows"],b["rows"],strict=True)):
        demand(row["delta"]==test["delta"],"fields")
        price = list(map(F,row["slope"]))
        target = F(test["data"][0]["P"][0])
        # Outward upper bound on the photon density inside the retained core.
        threshold = F(((target-F(g["heat"])-F("1e-6"))*10**8//(max(price)+PAD)),10**8)
        t = F(row["h"])**2
        demand(t<threshold<FAR and threshold*max(price)+threshold*PAD+F(g["heat"])<target,
               "readout")
        cut = F(-(-EXTRA*10**15//t),10**15)
        checks = []
        for d,m in zip(map(F,row["delta"]),price):
            checks.append([ground_above(d,FAR,STOP,TOLL,-4*(m-LOSS)),
                           ground6(d,threshold,FAR,-6*(m-cut))])
        rows.append(dict(delta=row["delta"],trial=str(t),threshold=str(threshold),
                         loss=str(cut),checks=checks,
                         reserve=str(target-F(g["heat"])-threshold*(max(price)+PAD))))
        if i%50==0:
            print(i,flush=True)
    contiguous(rows,"delta",scaled(".38"),scaled(".39"))
    demand(info==provenance(MAT,files),"source drift")
    return dict(**info,passed=True,gates=g,rows=rows,scope="Pass the gap in beta [12,20] separately.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    write(ap.parse_args().output,run())
