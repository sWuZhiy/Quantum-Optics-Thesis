"""Dominance of the optical and thermal Pareto arc, and absolute signal penalties."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_joint import (MODULES, STAGES, Family, LOW, FOLD, FoldStrip,
    FoldSlope, Signed, surface, S, I, point, box, fmt, scaled,
    demand, pair, partials, S_delta, provenance, verified, write, contiguous, envelope)

CODE = (*MODULES,"crossing_strip_front")
APERTURES = [box([".1248",h]) for h in (".148",".1456",".139",".133",".131")]


def inspect(family,i,d,span,price,drift):
    c,w = surface(family,d,i) if i<4 else (
        Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d)))
    cells = []
    for left in range(span.lo,span.hi,scaled(".0005")):
        t = I(left,min(span.hi,left+scaled(".0005")))
        y = partials(c,w,t)
        a,b = y["P_d"],y["Q_d"]
        z = dict(P=a,Q=b,S=S_delta(y),P90=a-point(".9")*price,
            P_joint=a+y["Pt"]*drift)
        demand(max(v.hi for v in z.values())<0,"ordering "+str((i,pair(z))))
        cells.append(dict(T=t.pair(),derivatives=pair(z)))
    contiguous(cells,"T",span.lo,span.hi)
    return dict(delta=d.pair(),T=span.pair(),cells=cells,derivatives=envelope(cells))


def run(folder):
    family = Family(folder)
    files = [folder/(j+".json") for j in ("joint","fold/joint-tip")]
    for n in ("low-","", "edge-","upper-","fold/"):
        files.extend([folder/(n+"peaks.json"),folder/(n+("loss" if n=="fold/" else "shift")+".json")])
    src = provenance(CODE,[*files,*family.files])
    joint,tail = map(verified,files[:2])
    demand(joint["passed"] and tail["passed"] and joint["tip"]==tail["tip"],"joint")
    blocks = []
    for i,slot in enumerate(joint["covered"]):
        a,b = map(verified,files[2*i+2:2*i+4])
        d = box(slot["delta"])
        price = box(b["derivatives"]["peak_P"])
        drift = box(slot["derivatives"]["T_joint"])
        windows = a["sectors"] if i<4 else {k:dict(T=v) for k,v in a["windows"].items()}
        span = APERTURES[i]
        demand(all(span.lo<=box(windows[k]["T"]).lo<=box(windows[k]["T"]).hi<=span.hi
                   for k in ("P","Q")),"peak windows")
        if i==4:
            d = box(b["delta"])
            td = [box(x["bounds"]["T_d"]) for x in tail["cells"]]+[drift]
            drift = I(min(x.lo for x in td),max(x.hi for x in td))
        demand(a["passed"] and b["passed"] and box(a["delta"]).lo<=d.lo<d.hi<=box(a["delta"]).hi
               and b["delta"]==d.pair() and drift.hi<0,"peak seams")
        blocks.append(inspect(family,i,d,span,price,drift))
        print(i,flush=True)
    contiguous(blocks,"delta",LOW.lo,box(joint["tip"]["d"]).hi)
    demand(src["hashes"]==provenance(CODE,[*files,*family.files])["hashes"],"source drift")
    return dict(**src,passed=True,delta=joint["delta"],tip=joint["tip"],blocks=blocks,
                derivatives=envelope(blocks),
                scope="Within T_P<=T<=T_Q and d < d_fold both absolute signals and "
                  "Q/P decrease with d at fixed T, changing g along coexistence. "
                  "The balanced amplitudes both decrease. The auxiliary .9 comparison "
                  "uses d(P-.9 P_max)/dd at fixed T.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
