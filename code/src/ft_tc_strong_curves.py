"""Rebuild samples for the two normal-state boundaries, not a peak finder."""
from pathlib import Path
import argparse

from ft_tc_bridge_thermal import response
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, provenance
from ft_tc_scale_series import mid
from ft_tc_strong_chart import Strong
from ft_tc_strong_peaks import CODE, T0
from ft_tc_upper_join import verified


def samples(c,z,w):
    end = mid(box(w["T_plus"]))
    top = mid(box(w["T_min"]))
    stations = [mid(box(x["T"])) for x in z["stations"].values()]
    grid = [T0+(end-T0)*j/192 for j in range(192)]+stations
    x=[]
    for t in sorted(grid,key=lambda u:u.lo):
        u=c.arc(t)
        x.append([u[k].pair() for k in ("T","g","P","Q")])
    x.append([w["T_plus"],w["g_lower"],["0","0"],["0","0"]])
    y=[[w["T_plus"],w["g_lower"]]]
    grid = [end+(point(".38")-end)*j/224 for j in range(1,225)]+[top]
    for t in sorted(grid,key=lambda u:u.lo):
        a=response(t,c.d).v
        y.append([t.pair(),(1/(4*a.sqrt())).pair()])
    return dict(delta=c.label,first=x,continuous=y)


def run(folder):
    files=[folder/(k+".json") for k in ("moments9","window","peaks9","join9")]
    data,w,p,j=map(verified,files)
    demand(j["passed"] and data["order"]==9,"global inputs")
    curves=[samples(Strong(data,z["delta"]),z,v)
            for z,v in zip(p["cases"],w["sections"],strict=True)]
    return dict(**provenance((*CODE,"strong_curves"),files),passed=True,
                columns=["T","g","P","Q"],rows=curves)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
