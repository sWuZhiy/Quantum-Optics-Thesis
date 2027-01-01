"""Audit the comparisons, including the first term that ceases to be physical."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response,point,box
from ft_tc_bridge_join import record
from ft_tc_scale_field import Field,power,provenance,D
from ft_tc_scale_series import compare_prior
from ft_tc_scale_fold import limit
from ft_tc_scale_peaks import separate
from ft_tc_scale_witness import audit
from ft_tc_open_trace import demand
from ft_tc_global_report import write,sha
from ft_tc_upper_join import verified
from ft_tc_enclosure import fmt,scaled


def corrections(doc):
    failures=[]
    gains=0
    rows=[r for r in doc["rows"] if r["tag"].startswith("1e-")]
    demand(len(rows)==20,"missing cuts")
    for r in rows:
        for k,values in r["relative_error"].items():
            if "next" not in values:
                failures.append([r["end"],r["tag"],k])
                continue
            a,b=[box(values[z]) for z in ("leading","next")]
            demand(a.sign() and b.mag()<min(abs(a.lo),abs(a.hi)), "no improvement")
            gains+=1
    demand(failures==[[0,"1e-5","gap"]],"wrong breakdown")
    return dict(improved=gains,nonpositive=failures)


def offsets(window,peaks):
    data=limit(window["thresholds"]["touch"])
    a=response(data["t"],data["d"])
    # On the shrinking arc S=Q/phi^2=T M'/M. At the merger M''=alpha''.
    log_slope=1/data["t"]+a.dd/a.d-a.d/a.v
    shift_t=data["F_delta"]*log_slope/(2*data["half_F_TT"])
    shift_g=8*power(data["g"],3)*a.d*shift_t
    q,p=peaks["Q"],peaks["phi"]
    diff_t=box(q["T"])-box(p["T"])
    diff_g=box(p["g"])-box(q["g"])
    demand(min(z.lo for z in (shift_t,shift_g,diff_t,diff_g))>0,"peak order")
    e=data["d"]-D
    return {k:v.pair() for k,v in dict(log_slope=log_slope,shift_T=shift_t,shift_g=shift_g,
            T_Q_minus_T_phi=diff_t,g_phi_minus_g_Q=diff_g,
            leading_error_T=shift_t*e/diff_t-1,leading_error_g=shift_g*e/diff_g-1).items()}


def run(folder):
    files=[folder/(tag+".json") for tag in
           ("field","window","scaling","peaks","fold","witness","prior","scaling-plot")]
    raw,window,series,peak,fold,probe=map(verified,files[:6])
    prior,plot=record(files[6]),verified(files[7])
    demand(prior["doi"]=="10.1088/1367-2630/13/5/053035","prior model")
    png=folder/plot["image"]
    demand(sha(png)==plot["sha256"], "image drift")
    demand(window["passed"] and series["passed"] and peak["passed"] and
           fold["passed"] and probe["passed"], "input flags")
    demand(len(prior["cases"])==2 and len(series["rows"])==68,"size")
    audit(probe,series)
    demand(len(probe["rows"])==5 and all(scaled(r["expansion"])==0 for r in probe["rows"]),
           "independent probes")
    demand(compare_prior(series["rows"])==series["improvement_factors"],"old check")
    replay=separate(Field(raw),series["ends"])
    demand(all(peak[k]==v for k,v in replay.items()),"peak replay")
    demand(len(fold["sections"])==5 and all(len(r["points"])==3 for r in fold["sections"]),
           "fold samples")
    z=fold["sections"][-1]
    errors=[(box(p[k])-1).mag() for p in z["points"] for k in
            ("phi_ratio","Q_ratio","gap_ratio")]
    demand(max(errors)<scaled("1e-5"),"near-fold check")
    return dict(**provenance(("scale_report","scale_fold","scale_peaks","scale_series",
            "scale_witness","scale_field","bridge_thermal","upper_join","global_report",
            "open_trace","enclosure"),[*files,png]),passed=True,delta=fmt(D.lo),
            corrections=corrections(series),offsets=offsets(window,peak["peaks"]),
            near_fold_max_ratio_error=fmt(max(errors)))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc=run(args.input.resolve())
    print(doc["corrections"],doc["near_fold_max_ratio_error"])
    write(args.output,doc)
