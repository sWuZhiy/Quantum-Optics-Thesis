"""Compare finite spectra, exact thermal mean requirements, and label errors."""
import argparse
import json
import math
from pathlib import Path

from ft_tc_enclosure import I, S, fmt
from ft_tc_global_report import sha, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, provenance, power
from ft_tc_strong_signal import SETTINGS, BASE, SIZES, ERROR
from ft_tc_strong_size_kernel import hi, decay
from ft_tc_strong_thermometry import SOURCES, TOL
from ft_tc_upper_join import verified

CODE = (*SOURCES,"strong_thermometry","strong_signal","strong_discrimination")


def lower_mean(t,g,p,tau,limit):
    """Any N giving both accurate corrected means has to pass this test.

    A continuous integral of the thermal covariance bounds the response.
    The variance bound comes from the driven oscillator, without a cutoff.
    """
    nb = hi(1/((1/(t+tau)).exp()-1))
    thermal = nb*(1+nb)+(1+2*nb)*(1+2*nb)/4
    target = power((1-TOL)*p,2)
    slope = power(g,4)/4
    linear = g*g*(1+2*nb-t+tau)
    demand(0<limit.lo and min(target.lo,slope.lo)>0,"mean domain")
    def fails(n):
        return (limit*(n*slope+linear+thermal/n)).hi<target.lo
    # n*slope+linear+thermal/n is convex. Both endpoints must fail.
    demand(fails(1) and not fails(10**15),"bracket")
    a,b = 1,10**15
    while b-a>1:
        m = (a+b)//2
        if fails(m):
            a=m
        else:
            b=m
    demand(fails(a) and b==a+1 and not fails(b),"integer exclusion")
    return dict(min_N=b,first_site=fmt((limit*(slope+linear+thermal)).hi),
                last_site=fmt((limit*(a*slope+linear+thermal/a)).hi),target=fmt(target.lo),
                max_Y12_over_P=fmt(((limit*(12*slope+linear+thermal/12)).sqrt()/p).hi))


def rounded_test(t,tau,rec):
    # Fixed eight-place energy density cut, rounded down towards -infinity.
    u = box(rec["threshold"])
    grid = S//10**8
    threshold = I((u.lo//grid)*grid)
    loss = tau/(t*t-tau*tau)*(u-threshold)
    rate = point(rec["rate_c"])-loss
    cold = point(rec["pref_c"])*decay(rate*rec["sufficient_N"])
    demand(rate.lo>0 and threshold.hi<=u.lo and cold.hi<TOL.lo,"rounded threshold")
    return dict(energy=fmt(threshold.lo),cold=fmt(cold.hi),hot=rec["hot_error"])


def verify_signal(path,d,k,z):
    obj=verified(path)
    demand(obj["passed"] and obj["base"]==BASE and obj["error"]==ERROR and
           tuple(w["N"] for w in obj["rows"])==SIZES,"thermal spectrum")
    status=path.parent/"status.json"
    if status.exists():
        a=json.loads(status.read_bytes())
        demand(a["exit"]==0 and a["phase"]=="complete" and a["hash"]==sha(path) and
               a["sha256"]==obj["hashes"]["code/src/ft_tc_strong_signal.py"],"worker")
    records = []
    for row in obj["rows"]:
        demand(row["delta"]==d and row["station"]==k and
               tuple(row[key] for key in ("T","g","P","Q"))==SETTINGS[d][k],"setting")
        # Settings are rounded to the printed precision. A thermal run at the
        # rounded parameters is not a proof about all true orientations.
        offsets = {key:fmt((point(str(row[key]))-box(z[key])).mag()) for key in ("T","g","P","Q")}
        demand(all(float(v)<2e-7 for v in offsets.values()),"station drift")
        for name,l in zip(("coarse","fine"),(24,30),strict=True):
            data=row[name]
            demand(data["dimension"]==l*2**row["N"] and data["levels"]==l,"dimension")
            for j,r in data["matches"].items():
                f,rn=r["total"],r["number"]
                demand(abs(r[j+"_ratio"]-1)<1e-7 and
                       .49<min(r["halving"])<=max(r["halving"])<.51 and
                       rn["tv"]<=r["field_tv"]+1e-11<=f["tv"]+2e-11 and
                       4*f["tv"]*math.atanh(f["tv"])<=r["J_sum"]+1e-14,"data processing")
                for ch in (f,rn):
                    demand(1<ch["necessary"]<=ch["sufficient"] and .4<ch["pe"]<.5,"sample range")
        p,q=(row["fine"]["matches"][j] for j in ("Y","U"))
        demand(p["U_ratio"]>10 and q["Y_ratio"]<.1,"false positive")
        records.append(dict(N=row["N"],offsets=offsets,tau_Y=p["tau"],tau_U=q["tau"],
                            U_over_Q=p["U_ratio"],Y_over_P=q["Y_ratio"],
                            Y_half=p["halving"][0],U_half=q["halving"][2],
                            cost_Y=p["total"],number_Y=p["number"],cost_U=q["total"],
                            tv_ratio=p["number"]["tv"]/p["total"]["tv"],
                            cutoff_distance=row["max_trace_distance"],
                            relative=row["max_relative"]))
    return records


def run(folder):
    paths=[folder/(k+".json") for k in ("thermometry","peaks9","join9","size_mean")]
    therm,peaks,joint,means=map(verified,paths)
    demand(therm["passed"] and joint["passed"] and means["target"]=="0.05",
           "prerequisites")
    cases=[]
    for a,b,m in zip(therm["cases"],peaks["cases"],means["cases"],strict=True):
        label=b["delta"]
        demand(a["delta"]==m["delta"]==label,"fields")
        st={}
        for key,z in b["stations"].items():
            path=folder/"worker"/(label[2:]+"-"+key)/"signal.json"
            raw=verify_signal(path,label,key,z)
            paths.append(path)
            if path.with_name("status.json").exists():
                paths.append(path.with_name("status.json"))
            rec=a["stations"][key]
            t,g,p=(box(z[j]) for j in ("T","g","P"))
            tau=point(rec["tau"])
            minimum=lower_mean(t,g,p,tau,point(rec["J_per_site_max"]))
            demand(minimum["min_N"]<rec["mean_N"]==m["stations"][key]["exact"]["best"]["N"],
                   "mean bounds order")
            st[key]=dict(necessary_means=minimum,threshold=rounded_test(t,tau,rec),finite=raw)
        cases.append(dict(delta=label,stations=st))
    return dict(**provenance(CODE,paths),passed=True,cases=cases,
                scope="Positive-temperature equilibrium. Numerical small rings, separate uncut bounds.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    r=run(args.input.resolve())
    for a in r["cases"]:
        print(a["delta"],[(k,z["necessary_means"]["min_N"],z["threshold"]["energy"])
                         for k,z in a["stations"].items()])
    write(args.output,r)
