"""Invert unequal relative thresholds and quantify the value of exchanging priorities."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_summary import CODE
from ft_tc_crossing_strip_joint import (Family, STAGES, station, peak, surface, at_joint,
    I, S, point, box, pair, provenance, demand, write, intersect, verified)
from ft_tc_strong_trade import ABS

CASES = {
    "thermal":(".85",".95",0,".39848735",".39848745"),
    "optical":(".95",".85",1,".39934346",".39934349"),
    "exact_thermal":(".9","1",4,".4001411003",".4001411005"),
    "exact_optical":("1",".9",4,".4001742875",".4001742879"),
    "equal":(".90",".90",1,".39875465",".39875499")}
MODULES = (*CODE,"crossing_strip_trade")


def cut(family,i,d,a,b):
    c,w=surface(family,d,i)
    f=STAGES[i][3]
    p,q=[station(c,w,k,f(d,k)) if f else peak(c,w,k) for k in ("P","Q")]
    if a.lo==S:
        x=p
        k=x["Q"]/q["Q"]-b
    elif b.lo==S:
        x=q
        k=x["P"]/p["P"]-a
    else:
        x=at_joint(c,w,I(p["T"].hi,q["T"].lo),q["Q"]*b/(p["P"]*a))
        k=intersect(x["P"]/(p["P"]*a),x["Q"]/(q["Q"]*b))-1
    return dict(sign=k,T=x["T"],g=x["g"],P=x["P"],Q=x["Q"],
                eta=(x["T"]-p["T"])/(q["T"]-p["T"]))


def invert(family,case):
    p,q,i,l,h=case
    a,b=point(p),point(q)
    d=box([l,h])
    x,y,z=[cut(family,i,f,a,b) for f in (I(d.lo),I(d.hi),d)]
    demand(x["sign"].hi<0<y["sign"].lo and not z["sign"].sign(),"bracket "+str(case))
    # Equality to the relative cuts holds exactly at the first admissible d.
    return dict(target=[p,q],delta=d.pair(),left=x["sign"].pair(),right=y["sign"].pair(),
                first=pair({k:v for k,v in z.items() if k!="sign"}))


def run(folder):
    family=Family(folder)
    files=[folder/"summary.json",folder/"design.json",*family.files]
    src=provenance(MODULES,files)
    final,examples=map(verified,files[:2])
    demand(final["passed"] and examples["passed"] and final["tip"]==examples["tip"]
           and min(box(final["transport"]["bounds"][k]).lo for k in ("A","B"))>0 and
           box(final["transport"]["bounds"]["H1"]).hi<0,"transport")
    rows={k:invert(family,v) for k,v in CASES.items()}
    old=examples["relative"][".90"]
    for k in ("T","g","P","Q"):
        intersect(box(old["values"][k+"_joint"]),box(rows["equal"]["first"][k]))
    def answer(case,k):
        return box(rows[case]["first"][k])
    comparisons=[]
    for first,second in (("thermal","equal"),("equal","optical"),("thermal","optical"),
                         ("exact_thermal","exact_optical")):
        gain={k:answer(first,k)/answer(second,k) for k in ("P","Q")}
        demand(min(v.lo for v in gain.values())>S,"gain")
        comparisons.append(dict(first=first,second=second,gain=pair(gain)))
    p,q=map(point,ABS["0.3985"])
    demand(answer("thermal","P").lo>p.hi and answer("thermal","Q").lo>q.hi
           and answer("equal","P").hi<p.lo and answer("equal","Q").hi<q.lo,
           "reassigned thresholds")
    demand(src["hashes"]==provenance(MODULES,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=examples["delta"],tip=final["tip"],
                rows=rows,comparisons=comparisons,
                scope="Each pair is optimal in both absolute signals subject to its two "
                      "relative floors. The comparisons are restricted to the stated cuts.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
