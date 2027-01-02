"""Verify all nested evidence hashes and the pressure-proof interfaces."""
from ft_tc_threshold_strip_grid import ROOT
from ft_tc_threshold_strip_window import CODE as SOURCE, BANDS
from ft_tc_threshold_strip_branch import (G, FIELD, verified, demand,
    contiguous, box, scaled, fmt, provenance, write, argparse, Path)
from ft_tc_threshold_strip_cover import TEMP, RIGHT, HEAT
from ft_tc_threshold_strip_contrast import P_END,Q_START,Q_END,ZONES

STAGES = ("grid","bounds","hot","far","cold","witness","cover","gain","contrast","branch","window")
CODE = (*SOURCE,"threshold_strip_audit")


def run():
    files=[FIELD/(name+".json") for name in STAGES]
    docs={k:verified(v) for k,v in zip(STAGES,files,strict=True)}
    demand(all(r["passed"] for r in docs.values()),"failed product")
    for key in ("cold","witness","cover","gain","contrast","branch"):
        doc=docs[key]
        demand(doc["delta"]==G.pair(),"longitudinal coverage")
        contiguous(doc["rows"],"delta",G.lo,G.hi)
    full=docs["cover"]
    for panel in full["rows"]:
        contiguous(panel["cells"],"T",TEMP.lo,TEMP.hi)
        for cell in panel["cells"]:
            if box(cell["T"]).lo>=RIGHT:
                demand(scaled(cell["P_upper"])<scaled(panel["P0min"]),"optical witness")
            if box(cell["T"]).hi<=HEAT:
                demand(box(cell["Q"]).mag()<scaled(panel["Qmin"]),"absolute heat")
            demand(box(cell["Q"]).lo>-scaled(panel["Qmin"]),"signed heat")
    tight=docs["contrast"]
    for panel in tight["rows"]:
        for label,l,h in ZONES:
            contiguous(panel[label],"T",l,h)
    branch=docs["branch"]
    temp=box(branch["T"])
    for panel in branch["rows"]:
        contiguous(panel["cells"],"T",temp.lo,temp.hi)
    demand(tight["T_P_lt"]==fmt(P_END) and tight["T_Q_open"]==[fmt(Q_START),fmt(Q_END)]
           and temp.lo<P_END<Q_START<Q_END<temp.hi,"temperature joins")
    fine=docs["window"]
    refined=box(fine["T_Q_open"])
    demand(Q_START<refined.lo<refined.hi<Q_END and fine["delta"]==G.pair(),"refined window")
    for label,l,h in BANDS:
        contiguous(fine[label],"delta",G.lo,G.hi)
        for row in fine[label]:
            contiguous(row["cells"],"T",l,h)
    paths={ROOT/k for d in docs.values() for k in d["hashes"]}
    paths.update(files)
    paths.add(ROOT/"code/tests/test_ft_tc_threshold_strip.py")
    paths.add(FIELD/"grid.jsonl.gz")
    info=provenance(CODE,sorted(paths))
    demand(all(info["hashes"][k]==v for d in docs.values() for k,v in d["hashes"].items()),
           "change while auditing")
    return dict(**info,passed=True,stages=STAGES,bases=sorted({d["base"] for d in docs.values()}),
                full_panels=len(full["rows"]),full_boxes=sum(len(p["cells"]) for p in full["rows"]),
                gain_panels=len(docs["gain"]["rows"]),contrast_panels=len(tight["rows"]),
                branch_boxes=sum(len(p["cells"]) for p in branch["rows"]),
                scope="Nested source and data hashes; recompute each stage for a full replay.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    write(cli.parse_args().output,run())
