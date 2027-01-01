"""Join three global onset charts. Replay old low chart and common brackets."""
import argparse
import json
from pathlib import Path
import subprocess

import ft_tc_rectangle as cold
import ft_tc_bridge as bridge
import ft_tc_bridge_sections as cuts
import ft_tc_upper_join as upper
from ft_tc_enclosure import scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified, box

OLD = ROOT/"results"/"runs"/"2027-01-01-ft-tc-global"
UP = OLD.parent/"2027-01-01-ft-tc-upper"
BOUNDS = [".137",".19",".39",".40026"]


def record(path):
    data = json.loads(path.read_bytes())
    demand(data["hashes"] and data["seed"] is None, "missing provenance")
    for name,digest in data["hashes"].items():
        file = (ROOT/name).resolve()
        demand(file.is_relative_to(ROOT) and sha(file)==digest, "source drift "+name)
    return data


def compare(saved,new):
    demand({**saved, "base":new["base"]} == json.loads(json.dumps(new)), "replay mismatch")


def seams(sections,low,top):
    demand(top["T"]==[".185",".26"] and top["delta"]==[".12",".39"], "upper domain")
    demand(len(sections["rows"])==11 and len(sections["isotherms"])==7, "cut count")
    for key,fixed,axis,expected in (("rows","delta","T",cuts.DELTAS),
                                    ("isotherms","T","delta",cuts.TEMP)):
        group = sections[key]
        demand(tuple(r[fixed] for r in group)==expected, "cut coordinates")
        for r in group:
            v=box(r[axis])
            demand(0<v.hi-v.lo<=2*cuts.RADIUS and box(r["a4"]).sign()==0 and
                   [box(k).sign() for k in r["signs"]]==[-1,1] and
                   min(box(r[k]).lo for k in ("a6","F_T","F_delta","g"))>0 and
                   box(r["curve_slope"]).hi<0,"uncertain section")
        demand(all(box(a[axis]).lo>box(b[axis]).hi for a,b in zip(group,group[1:])),
               "crossing order")
    rows,lines = sections["rows"],sections["isotherms"]
    # The old certificate predates per-source records. Its digest is in both
    # the sections manifest and the replayed cold rectangle.
    other = cuts.check_seams(rows,lines,verified(cuts.UPPER),json.loads(cuts.POCKET.read_bytes()))
    demand(other==sections["previous_seam_boxes"], "historical bracket drift")
    seam, = (r for r in low["widths"] if r.get("delta")=="0.4001")
    d = {r["delta"]:r["T"] for r in rows}
    t = {r["T"]:r["delta"] for r in lines}
    l,h = box(seam["left"]),box(seam["right"])
    a,b = box(d[".39"]),box(d[".4001"])
    demand(scaled(".185")<a.lo<a.hi<scaled(".19") and
           l.hi<scaled(".137")<h.lo<b.lo<b.hi<h.hi<scaled(".14"),"wrong branch")
    return dict(upper_T=a.pair(), old_cut_delta=t[".14"], overlap_T=b.pair(),
                other_T=l.pair(), exit_delta=t[".137"], peak_T=top["seams"]["peak_T"])


def run(folder):
    p=folder/"proof.json"
    proof=record(p)
    summary=bridge.audit(proof)
    demand(summary==proof["summary"] and proof["model"]["bounds"]==BOUNDS, "bridge summary")
    budget=verified(folder/"analytic.json")
    expected=json.loads(json.dumps(bridge.analytic.panel()))
    demand(all(budget[k]==v for k,v in expected.items()),"analytic records")
    archive=record(OLD/"rectangle.json")
    demand(archive["T"]==["0.1","0.14"] and archive["delta"]==["0.4001","0.40026"],
           "cold domain")
    top=verified(UP/"joined.json")
    compare(top,upper.compute(UP))
    low=verified(OLD/"summary.json")
    cuts_doc=verified(folder/"sections.json")
    links=seams(cuts_doc,low,top)
    compare(archive,cold.evaluate(OLD/"grid"))
    files=[Path(__file__).resolve(),p,folder/"analytic.json",folder/"sections.json",
           UP/"joined.json",OLD/"summary.json",OLD/"rectangle.json"]
    return dict(seed=None,base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),J="-0.2",omega="1",bounds=BOUNDS,passed=True,
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files},
                bridge=summary,seams=links,fold_delta=archive["fold_delta"],
                scope="Connected change of order at onset on the union of three windows.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run(args.input.resolve())
    print(result["seams"])
    write(args.output,result)
