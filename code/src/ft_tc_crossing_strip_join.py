"""Join all four domains, check the old bridge, and order the end sections."""
import argparse
import json
from pathlib import Path

from ft_tc_bridge import audit as bridge_audit
from ft_tc_crossing_strip_local import DOMAIN, BASE, START, FINISH, MAX_X, I, S, fmt, scaled
from ft_tc_crossing_strip_peaks import audit as peak_audit, TURN, WINDOWS
from ft_tc_crossing_strip_shift import envelope
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance, box
from ft_tc_upper_join import verified

BRIDGE = ROOT/"results"/"runs"/"2027-01-01-ft-tc-bridge"/"proof.json"
CODE = ("crossing_strip_join","crossing_strip_local","crossing_strip_peaks",
        "crossing_strip_shift","bridge","scale_field","upper_join","rectangle",
        "global_report","enclosure","open_trace")


def check_bridge():
    p = json.loads(BRIDGE.read_bytes())
    for k,v in p["hashes"].items():
        f = (ROOT/k).resolve()
        demand(f.is_relative_to(ROOT) and sha(f)==v,"bridge input "+k)
    a,b,d,e = map(scaled,p["model"]["bounds"])
    summary = bridge_audit(p)
    demand(p["summary"]==summary and summary["signs"]["beta"]["bounds"][1].startswith("-")
           and box(summary["signs"]["beta"]["bounds"]).hi<0 and
           d<=DOMAIN.lo<DOMAIN.hi<=e and a<FINISH.lo<3*S//16<b,"bridge seams")
    return dict(T=[".166",".1875"],F_beta=summary["signs"]["beta"]["bounds"],
                field_boxes=summary["tested"])


def extrema(row):
    p,q = row["stations"]["P"],row["stations"]["Q"]
    z = row["metrics"]
    return dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],
                peak_P=p["P"],peak_Q=q["Q"],dT=z["dT"],dg=z["dg"],
                contrast_P=z["P_contrast"],contrast_Q=z["Q_contrast"])


def run(folder):
    inputs = [folder/(name+".json") for name in ("cold","peaks","far","hotaudit","shift")]
    files = [*inputs,BRIDGE,BASE/"peaks9.json"]
    source = provenance(CODE,files)
    data = list(map(verified,inputs))
    demand(all(r["passed"] and r["delta"]==DOMAIN.pair() for r in data),"strip domains")
    cold,arc,far,hot,shift = data
    demand(box(cold["T"]).pair()==I(0,START.hi).pair() and
           box(arc["T"]).pair()==I(START.lo,FINISH.hi).pair() and
           box(far["T"]).lo<=START.lo<FINISH.hi<=box(far["T"]).hi and
           scaled(arc["upper_x"])==scaled(far["x_min"])==MAX_X.lo and
           hot["beta"]==["0","16/3"],"domain joints")
    bridge = check_bridge()
    contiguous(cold["cells"],"delta",DOMAIN.lo,DOMAIN.hi)
    margins = {k:fmt(min(scaled(v["margins"][k]) for v in cold["cells"])) for k in ("M","P","Q")}
    demand(min(map(scaled,margins.values()))>0 and
           min(scaled(v["gain_min"]) for v in cold["cells"])>0,"cold extrema")
    cells = [{k:box(v) for k,v in line.items()} for line in arc["cells"]]
    local = peak_audit(cells)
    demand(local["sectors"]==arc["sectors"] and local["lower"]==arc["lower"] and
           cells[-1]["F"].lo>0 and arc["T_star"]==TURN.pair(),"local extrema")
    contiguous(shift["cells"],"delta",DOMAIN.lo,DOMAIN.hi)
    slopes = envelope(shift["cells"])
    demand(slopes==shift["derivatives"],"derivative records")
    anchors = verified(files[-1])
    demand(anchors["passed"] and anchors["order"]==9 and
           [r["delta"] for r in anchors["cases"]]==DOMAIN.pair(),"end sections")
    low,high = map(extrema,anchors["cases"])
    ranges = {}
    for k,bounds in slopes.items():
        direction = 1 if k in ("T_P","g_P","g_Q") else -1
        demand(box(bounds).sign()==direction,"motion "+k)
        a,b = box(low[k]),box(high[k])
        if direction<0:
            a,b = b,a
        demand(0<a.lo<=a.hi<b.lo<=b.hi,"end order "+k)
        ranges[k] = I(a.lo,b.hi).pair()
    for k,v in WINDOWS.items():
        t = box(ranges["T_"+k])
        demand(v.lo<t.lo<t.hi<v.hi,"temperature sanity")
    for k,j in (("dT","dT"),("dg","dg"),("contrast_P","relative_P"),
                ("contrast_Q","relative_Q")):
        demand(box(ranges[k]).lo>scaled(local["lower"][j]),"integral sanity")
    demand(provenance(CODE,files)["hashes"]==source["hashes"],"source drift")
    return dict(**source,passed=True,delta=DOMAIN.pair(),T=["0","infinity"],x=["0","infinity"],
                T_star=TURN.pair(),bounds=ranges,d_dDelta=slopes,
                bridge=bridge,cold_margins=margins,
                scope="Two unique global peak temperatures on the coexistence boundary for "
                      "each Delta. Every cold optimizer is bounded, but uniqueness below "
                      ".06 and the sign of the cold latent heat are not inferred.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
