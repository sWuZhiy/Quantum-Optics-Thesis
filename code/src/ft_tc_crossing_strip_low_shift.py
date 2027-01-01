"""Motion and relative costs for d<.3985, extended to the .398 witness."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_low_local import LowStrip, LowSlope
from ft_tc_crossing_strip_low_peaks import MODULES, WINDOWS, LOW, TURN
from ft_tc_crossing_strip_shift import (Family, I, S, fmt, point, box, pm, demand,
    write, pair, contiguous, provenance, mid, intersect, station, envelope, verified)
from ft_tc_scale_field import power
from ft_tc_scale_series import root
CODE = (*MODULES,"crossing_strip_low_shift")


def bracket(d,k):
    y = 1000*(mid(d)-I(LOW.lo))
    if k=="P":
        guess = point(".124925")+point(".000299")*y+pm(point(".00004"))
    else:
        guess = point(".14752")-point(".00475")*y+pm(point(".00019"))
    return intersect(guess,WINDOWS[k])


def section(family,d):
    c,w = LowStrip(family,d),LowSlope(family,d)
    p,q = [station(c,w,k,bracket(d,k)) for k in ("P","Q")]
    f = lambda t:c.at(t).a[1]
    demand(f(I(TURN.lo))[0].hi<0<f(I(TURN.hi))[0].lo,"upper bracket")
    t = root(TURN,lambda v:f(v)[0],lambda v:f(v)[1])
    dt = -w.at(t).a[1][0]/f(t)[1]
    x = c.at(t).val
    g = 1/(4*x(I(0)).sqrt())
    dg = -8*power(g,3)*(w.at(t).val(I(0))+dt*x(I(0),0,1))
    u,v = q["T"]-p["T"],p["g"]-q["g"]
    a,b = t-q["T"],q["g"]-g
    u1,v1 = q["dT"]-p["dT"],p["dg"]-q["dg"]
    a1,b1 = dt-q["dT"],q["dg"]-dg
    cp,cq = 1-q["P"]/p["P"],1-p["Q"]/q["Q"]
    tt,tg = u/(u+a),v/(v+b)
    values = dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],T_star=t,g_star=g,
        peak_P=p["P"],peak_Q=q["Q"],dT=u,dg=v,contrast_P=cp,contrast_Q=cq,
        T_QS=a,g_QS=b,theta_T=tt,theta_g=tg)
    inequalities = dict(P_g=cp-tg*tg,T_P=tt*tt-cp,Q_T=cq-tt*tt,
        coupling_half=1-2*tg,temperature_half=2*tt-1)
    def contrast(left,right,k):
        cross = right[k+"_d"]+right[k+"t"]*right["dT"]
        return (left["dPeak"]*right[k]/left[k]-cross)/left[k]
    drift = dict(T_P=p["dT"],T_Q=q["dT"],g_P=p["dg"],g_Q=q["dg"],
        peak_P=p["dPeak"],peak_Q=q["dPeak"],T_star=dt,g_star=dg,
        dT=u1,dg=v1,T_QS=a1,g_QS=b1,theta_T=(u1*a-u*a1)/power(u+a,2),
        theta_g=(v1*b-v*b1)/power(v+b,2),contrast_P=contrast(p,q,"P"),
        contrast_Q=contrast(q,p,"Q"))
    return dict(delta=d.pair(),values=pair(values),margins=pair(inequalities),
                derivatives=pair(drift))


def issues(r):
    return [k for k,v in r["derivatives"].items()
            if box(v).sign()!=(1 if k in ("T_P","g_P","g_Q","g_star") else -1)]+[
            k for f in ("values","margins") for k,v in r[f].items() if box(v).lo<=0]


def run(folder):
    f = folder/"low-peaks.json"
    family = Family(folder)
    data = verified(f)
    demand(data["passed"] and data["delta"]==LOW.pair() and
           data["T_star"]==TURN.pair() and
           all(data["sectors"][k]["T"]==w.pair() for k,w in WINDOWS.items()),"peak ranges")
    files = [f,*family.files]
    src = provenance(CODE,files)
    grid = [LOW.lo+(LOW.hi-LOW.lo)*i//50 for i in range(51)]
    rows = []
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        row = section(family,I(a,b))
        demand(not issues(row),"motion "+str((row["delta"],issues(row))))
        rows.append(row)
        if i%10==9:
            print(i+1,flush=True)
    contiguous(rows,"delta",LOW.lo,LOW.hi)
    ends = [section(family,I(z)) for z in (LOW.lo,LOW.hi)]
    demand(not any(issues(r) for r in ends),"endpoints")
    demand(src["hashes"]==provenance(CODE,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=LOW.pair(),endpoints=ends,cells=rows,
                derivatives=envelope(rows),
                scope="Peak derivatives along d. The temperature midpoint lies before "
                      "Q, the coupling midpoint after Q. theta_g^2 < C_P < theta_T^2 < C_Q.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
