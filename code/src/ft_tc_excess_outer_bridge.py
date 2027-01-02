"""Close the interval between beta=16/3 and 6, including the F<0 portions."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from ft_tc_bridge import (read_data, checked_budget, audit, grid, END, SOURCES, Tensor,
    P, partition, fields, rescale, scaled, fmt, demand, write, I, S)
from ft_tc_scale_field import point, box, provenance
from ft_tc_excess_outer_hot import BRIDGE, digest, quartic_box
from ft_tc_upper_bounds import enclose
from ft_tc_global_report import ROOT

CODE = (*SOURCES,"scale_field","excess_outer_hot","excess_outer_bridge")


def piece(tensors,domain,xmin):
    b0,b1,d0,d1 = grid.axes()
    beta = I(enclose(F(16,3)).lo,6*S)
    s = rescale(beta,b0,b1)
    t = rescale(domain,d0,d1)
    t = I(max(-S,t.lo),t.hi)
    demand(d0.lo<=domain.lo<domain.hi<=d1.hi and -S<=s.lo<s.hi<=S,"bridge axes")
    f = quartic_box(point(".166"),I(domain.lo)).v
    # For F<0, 16*(1-rho)*beta*F/x >= 96*Fmin/x_min.
    shift = 96*I(min(0,f.lo))/xmin
    err = scaled(checked_budget()["field"])
    def check(a,b):
        alpha = tensors["a"].at(a,b)[0].lo-err
        if alpha<=0 or 16*alpha*alpha*END<=S**3:
            return
        poly = {k:P(v.at(a,b)) for k,v in tensors.items() if k!="a"}
        poly["det"] += shift
        blocks = fields(poly,END,err)
        if blocks:
            return dict(alpha=fmt(alpha),cells=blocks)
    rows = partition(s,t,check,2)
    print(domain.pair(),len(rows),flush=True)
    return dict(delta=domain.pair(),x_min=xmin.pair()[0],F_low_at_166=f.pair(),
                adjustment=shift.pair(),s=s.pair(),t=t.pair(),rows=rows)


def run():
    old = json.loads(BRIDGE.read_bytes())
    demand(all(digest(ROOT/k)==v for k,v in old["hashes"].items()),"bridge provenance")
    stats = audit(old)
    demand(stats==old["summary"] and box(stats["signs"]["beta"]["bounds"]).hi<0
           and box(stats["signs"]["longitudinal"]["bounds"]).lo>0,"monotonicity")
    data,files = read_data(BRIDGE.parent/"grid")
    tensors = {k:Tensor(v) for k,v in data.items() if k!="a4"}
    parts = [piece(tensors,box([a,b]),point(x)) for a,b,x in
             ((".395",".3975",".03"),(".39",".395",".06"))]
    return dict(**provenance(CODE,[BRIDGE,*files]),passed=True,T=["1/6","3/16"],
                parts=parts,scope="R < alpha only for x >= x_min on each part.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run())
