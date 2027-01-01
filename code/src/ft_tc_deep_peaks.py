"""Recompute the low arc and its extrema at the new fixed field."""
import argparse
from pathlib import Path

from ft_tc_global_report import write
from ft_tc_deep_chart import Deep, MODULES, certificates, DOMAIN
from ft_tc_enclosure import fmt
from ft_tc_low_peaks import check, cover, pair, peak
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, provenance
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

LOWER = Path(__file__).resolve().parents[2]/"results/runs/2027-01-01-ft-tc-lower"
SOURCES = (*MODULES,"deep_peaks")


def analyze(c,w):
    probes = check(c)
    for t in (".09",".093",".09453682710065",".13979"):
        a = c.at(point(t))
        z = sextic_box(a.t,c.d)
        demand(all(not (z[k]-a.a[i][0]).sign() for i,k in enumerate(("a2","a4","a6"))),
               "extended response")
        probes.append(t)
    demand(c.label==w["delta"] and DOMAIN.lo<box(w["T_minus"]).lo
           and DOMAIN.hi>box(w["T_plus"]).hi,"window")
    cells = cover(c,w)
    p,q = (peak(c,name,cells) for name in ("P","Q"))
    dg = p["g"]-q["g"]
    metrics = dict(dg=dg,dT=q["T"]-p["T"],g_ppm=dg*1000000/p["g"],
                   abs_dP=p["P"]-q["P"],abs_dQ=q["Q"]-p["Q"],
                   P_contrast=1-q["P"]/p["P"],Q_contrast=1-p["Q"]/q["Q"],
                   width=box(w["g_upper"])-box(w["g_lower"]))
    demand(all(z.lo>0 for z in metrics.values()),"peak order")
    return dict(delta=c.label,cut=w["cut"],P=pair(p),Q=pair(q),
                metrics=pair(metrics),checks=probes,cells=cells)


def compare(z,old):
    ratios = {}
    for key in ("dg","dT","abs_dP","abs_dQ","P_contrast","Q_contrast"):
        ratios[key] = box(z["metrics"][key])/box(old["metrics"][key])
    for name in ("P","Q"):
        for key in (name,"height","one_percent_T"):
            ratios[name+"_"+key] = box(z[name][key])/box(old[name][key])
    demand(all((v-1).lo>0 for v in ratios.values()),"growth check")
    return pair(ratios)


def run(folder):
    files = [folder/"window.json",folder/"moments.json",LOWER/"refined.json"]
    win,mom,old = map(verified,files)
    w, = win["sections"]
    demand(win["passed"] and old["passed"] and old["cases"][0]["delta"]=="0.4001","inputs")
    c = Deep(mom,point(w["cut"]))
    z = analyze(c,w)
    ell,disks,errs = certificates()
    return dict(**provenance(SOURCES,files),passed=True,cases=[z],
                ratios=compare(z,old["cases"][0]),ellipse=ell,disks=disks,
                budgets=[[fmt(v.hi) for v in line] for line in errs])


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = run(args.input.resolve())
    print(len(data["cases"][0]["cells"]),data["cases"][0]["metrics"]["dg"])
    write(args.output,data)
