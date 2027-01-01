"""Peak derivatives at and below the zero-temperature tricritical field."""
import argparse
from pathlib import Path

from ft_tc_crossing_strip_edge_local import EdgeStrip, EdgeSlope, EDGE
from ft_tc_crossing_strip_edge_peaks import MODULES, WINDOWS
from ft_tc_crossing_strip_shift import (Family, I, S, fmt, point, box, pm, demand,
                                        write, pair, contiguous, provenance, mid,
                                        intersect, station, envelope, verified)
CODE = (*MODULES,"crossing_strip_edge_shift")


def bracket(d,k):
    """The predictors are only used before checking signs and curvature."""
    y = 2000*(mid(d)-I(EDGE.lo))
    if k=="P":
        guess = point(".1253733")+point(".00015")*y+pm(point(".00004"))
    else:
        guess = (point(".138399")-point(".0045")*y-point(".00155")*y*y
                 +pm(point(".00054")))
    return intersect(guess,WINDOWS[k])


def section(family,d):
    c,w = EdgeStrip(family,d),EdgeSlope(family,d)
    p,q = [station(c,w,k,bracket(d,k)) for k in ("P","Q")]
    def contrast(a,b,k):
        cross = b[k+"_d"]+b[k+"t"]*b["dT"]
        return (a["dPeak"]*b[k]/a[k]-cross)/a[k]
    drift = dict(T_P=p["dT"],T_Q=q["dT"],g_P=p["dg"],g_Q=q["dg"],
                 peak_P=p["dPeak"],peak_Q=q["dPeak"],dT=q["dT"]-p["dT"],
                 dg=p["dg"]-q["dg"],contrast_P=contrast(p,q,"P"),contrast_Q=contrast(q,p,"Q"))
    demand(all(v.sign()==(1 if k in ("T_P","g_P","g_Q") else -1)
               for k,v in drift.items()),"slope "+str((d.pair(),pair(drift))))
    def keep(row):
        return pair({k:row[k] for k in ("T","g","P","Q","Ptt","Qtt","Pt","Qt",
                                       "P_d","Q_d","P_Td","Q_Td","M_d","Mt")})
    return dict(delta=d.pair(),P=keep(p),Q=keep(q),derivatives=pair(drift))



def endpoint(family):
    row = section(family,I(EDGE.hi))
    p,q = [{k:box(v) for k,v in row[key].items()} for key in ("P","Q")]
    values = dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],
                  peak_P=p["P"],peak_Q=q["Q"],dg=p["g"]-q["g"],dT=q["T"]-p["T"],
                  contrast_P=1-q["P"]/p["P"],contrast_Q=1-p["Q"]/q["Q"])
    demand(min(v.lo for v in values.values())>0,"edge orientation")
    return dict(section=row,values=pair(values))


def run(folder):
    f = folder/"edge-peaks.json"
    data = verified(f)
    family = Family(folder)
    demand(data["passed"] and data["delta"]==EDGE.pair() and
           all(data["sectors"][k]["T"]==w.pair() for k,w in WINDOWS.items()),"peak ranges")
    src = provenance(CODE,[f,*family.files])
    grid = [EDGE.lo+(EDGE.hi-EDGE.lo)*i//50 for i in range(51)]
    rows = []
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        rows.append(section(family,I(a,b)))
        if i%5==4:
            print(i+1,flush=True)
    contiguous(rows,"delta",EDGE.lo,EDGE.hi)
    end = endpoint(family)
    demand(src["hashes"]==provenance(CODE,[f,*family.files])["hashes"],"source drift")
    return dict(**src,passed=True,delta=EDGE.pair(),anchor=end,derivatives=envelope(rows),cells=rows,
                scope="Partial T derivatives locate stationary points. Total d/dDelta "
                      "derivatives include motion of the peak and of the onset coupling.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
