"""Independent real-temperature tests on both sides of every proposed crossing."""
import argparse
from pathlib import Path
from ft_tc_crossing_fredholm import (Fredholm, SOURCES, inputs, pt, power, S, lower,
                                      ZERO, fmt, series, demand)
from ft_tc_crossing_levels import global_normal
from ft_tc_global_report import write
from ft_tc_scale_field import provenance

CODE = (*SOURCES, "crossing_levels", "crossing_sides")
# Deliberately widened brackets. Each endpoint test ignores the other method.
SETTINGS = (
    (".04",".425193",(
        (".206932150",None), (".206932153",".017542848"),
        (".208",".012"), (".20954827485",".004600593"), (".20954827488",None))),
    (".05",".4300436",(
        (".2174724767",None), (".2174724769","0"),
        (".21786","0"), (".2182526859","0"), (".2182526862",None))),
)


def single(folder,delta,price,trial):
    time,x = trial
    side = Fredholm(folder,delta,time,jets=0)
    xmax = pt(".55")
    if x is None:
        leaves = global_normal(side,price,xmax)
        return dict(T=time,x=None,normal=True,leaves=leaves)
    co = side.bracket(price,xmax)
    sign = series(co,pt(x))
    demand(sign.hi<0,"negative trial required at "+time)
    return dict(T=time,x=x,normal=False,det_per_x=sign.pair())


def run(folder):
    paths = inputs(folder,"weak",8)
    meta = provenance(CODE,paths)
    cases = []
    for d,g,settings in SETTINGS:
        m = 1/(16*power(pt(g),2))
        rows = [single(folder,d,m,v) for v in settings]
        demand([v["normal"] for v in rows]==[True,False,False,False,True],"pattern")
        lo,hi = pt(rows[3]["T"])-pt(rows[1]["T"]),pt(rows[4]["T"])-pt(rows[0]["T"])
        cases.append(dict(delta=d,g=g,tests=rows,width=[fmt(lo.lo),fmt(hi.hi)]))
        print(d,cases[-1]["width"],flush=True)
    demand(meta["hashes"]==provenance(CODE,paths)["hashes"], "input drift")
    return dict(**meta,passed=True,cases=cases,
                scope="Sign tests and separation of brackets only. Root counts checked separately.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
