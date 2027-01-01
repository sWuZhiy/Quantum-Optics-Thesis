"""Model-calibrated indirect heat from three independent coupling searches."""
import argparse
from fractions import Fraction
from pathlib import Path

from ft_tc_deep_center import locate, Design
from ft_tc_enclosure import I, S, ONE, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power, provenance
from ft_tc_strong_peaks import CODE, Strong, bounds
from ft_tc_strong_size import (MODULES, estimate as photon, sampling, passed,
                               CENTER_GAIN, CENTER_LIMIT)
from ft_tc_strong_size_kernel import parameters, certify_tail
from ft_tc_upper_join import verified

SOURCES = tuple(dict.fromkeys((*CODE,*MODULES,"strong_size_slope")))
STEP = ".0015"
END_STEPS = 14
PAD = {"0.3985":"5e-9","0.3995":"5e-10"}


def estimate(design,n,measure):
    """No thermodynamic solution is passed to any of the three searches."""
    p = photon(design["center"],n,measure)
    dt = Fraction(design["half_step"])
    t = Fraction(design["center"]["temperature"])
    plan = Design(**design["endpoint"])
    if n<plan.N:
        raise ValueError("insufficient size")
    ends = []
    for sign in (-1,1):
        left,right = locate(lambda g:measure("slope",t+sign*dt,g),plan)
        ends.append((left+right)/2)
    if ends[0]<=ends[1]:
        raise ArithmeticError("slope not resolved")
    q = float(t*(ends[0]-ends[1])/(dt*p["g"]))*p["P"]
    return dict(**p,Q_indirect=q,endpoints=ends)


def endpoint(chart,t,plan):
    z = chart.arc(t)
    raw = bounds(chart,z)
    v = parameters(raw,t,point(plan.T_error))
    dg = point(plan.g_error)
    bracket = box([plan.left,plan.right])
    gr = bracket+pm(dg)
    q = point(plan.threshold)
    pad = point(plan.pad)
    demand(bracket.lo<v["g"].lo<=v["g"].hi<bracket.hi and
           gr.lo>0 and bracket.hi-bracket.lo>2*pad.hi and pad.lo>dg.hi,
           "endpoint search")
    scale = q*gr/(v["g"]*v["p"].sqrt())
    center = {kind:certify_tail(v,plan.N,pad-dg,scale/(1+sign*CENTER_GAIN),gr,kind,True)
              for sign,kind in ((1,"normal"),(-1,"left"))}
    demand(passed(center,CENTER_LIMIT),"endpoint error")
    return dict(bounds=raw,center=center)


def station(chart,source,key,name,row):
    plan = Design(**source["design"]["plan"])
    t = point(source["design"]["temperature"])
    h = point(STEP)
    probe = plan._replace(pad=PAD[chart.label],steps=END_STEPS)
    ends = [endpoint(chart,t+i*h,probe) for i in (-1,1)]
    gl,gh = [box(v["bounds"]["g"]) for v in ends]
    radius = point(probe.pad)+(point(probe.right)-point(probe.left))/2**(probe.steps+1)
    true_t,true_g,p,q = [box(row[k]) for k in ("T","g","P","Q")]
    arc = chart.arc(true_t)
    exact = -8*power(arc["g"],3)*arc["Mt"]
    demand((q+2*true_t*p*exact/true_g).sign()==0 and exact.hi<0 and
           plan.N==source["N"] and (gl-gh-2*radius).lo>0,"coexistence slope")
    nominal = (gh-gl)/(2*h)
    observed = nominal+pm(radius/h)
    rel = observed/exact
    center = point(source["radius"])
    factor = (ONE+pm(point(key)))*rel*t/true_t/(ONE+pm(center)/true_g)
    demand((factor-1).mag()<S//10,"indirect heat")
    return dict(tag=name,design=dict(center=source["design"],endpoint=probe._asdict(),
                                      half_step=STEP),endpoints=ends,
                g_endpoint_radius=fmt(radius.hi),reference_slope=exact.pair(),
                nominal_slope=nominal.pair(),observed_slope=observed.pair(),
                slope_error=fmt((rel-1).mag()),Q_factor=factor.pair(),
                relative_Q=fmt((factor-1).mag()),Q=(q*factor).pair(),
                P=(p*(ONE+pm(point(key)))).pair(),shots=2*101+plan.steps+2*END_STEPS)


def run(folder):
    paths = [folder/k for k in ("size.json","peaks9.json","moments9.json","join9.json")]
    size,peaks,moments,joined = map(verified,paths)
    demand(all(v["passed"] for v in (size,peaks,moments,joined))
           and peaks["order"]==moments["order"]==joined["order"]==9,"source")
    groups = []
    for case in peaks["cases"]:
        c = Strong(moments,case["delta"])
        key = ".05" if c.label=="0.3985" else ".02"
        for method in (("retuned","common","relaxed") if key==".05" else ("retuned",)):
            rows,records = {},[]
            for tag in ("P","joint","Q"):
                z, = [w for w in size["cases"] if w["tag"]==tag and w["delta"]==c.label]
                src = z["targets"][key][method]
                records.append(src)
                rows[tag] = station(c,src,key,tag,case["stations"][tag])
            margins = {}
            for name,first,last in (("P","P","Q"),("Q","Q","P")):
                mid = box(rows["joint"][name])
                gaps = [box(rows[first][name])-mid,mid-box(rows[last][name])]
                demand(min(w.lo for w in gaps)>0,"three-station ordering")
                margins[name] = [fmt(w.lo) for w in gaps]
            budget = sampling(records)
            shots = budget["total"]+6*END_STEPS
            risk = point(budget["any_failure"])+6*END_STEPS*CENTER_LIMIT
            n = max(u["N"] for u in records)
            demand(shots==sum(x["shots"] for x in rows.values()) and risk.hi<S//10**6,
                   "sampling and classification risk")
            groups.append(dict(delta=c.label,method=method,photon_error=key,
                               common_N=n,shots=shots,any_failure=fmt(risk.hi),
                               margins=margins,stations=rows))
            print(c.label,method,n,shots,fmt(risk.hi),
                  [round(float(v["relative_Q"]),6) for v in rows.values()])
    combined = sum(point(z["any_failure"]).hi for z in groups)
    demand(len(groups)==4 and combined<S//10**6,"combined sampling budget")
    return dict(**provenance(SOURCES,paths),passed=True,groups=groups,
                all_group_shots=sum(z["shots"] for z in groups),all_group_failure=fmt(combined),
                scope="Fresh equilibrium samples. One simultaneous risk bound per group. Indirect heat only.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    write(args.output,result)
