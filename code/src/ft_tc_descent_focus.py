"""Bound locations, heights and optical readouts of all global peaks on fixed field cuts."""
import argparse
from fractions import Fraction as F
from pathlib import Path
from ft_tc_descent_field import (SET,pt,fmt,box,scaled,provenance,write,demand,FIELD,verified,
                                 Family,Section,evaluate,optical_slope,TEMP,I,S,contiguous)


CASES = ((".38",".11948",".17618"),(".3825",".120245",".17411"),
         (".385",".121",".17176"),(".3875",".121765",".16905"),(".39",".12252",".16585"))
CODE = (*SET,"descent_focus")
PL = scaled(".128")
QL = scaled(".142")


def bound(c,key,anchor,step):
    left,right = (TEMP.lo,PL) if key=="P" else (QL,TEMP.hi)
    trial = evaluate(c.on(pt(anchor)))
    val = trial[key].lo
    demand(val>0,"trial sign")
    def check(l,r,j=0):
        a = None
        try:
            s = c.on(I(l,r))
            a = evaluate(s)
            y = a[key]
            price = y.hi if key=="P" else y.mag()
            rec = dict(T=s.t.pair())
            if price<val:
                return [dict(**rec,below=fmt(price))]
            if key=="P" and a["x"].lo>0:
                p = optical_slope(s,a)
                if p.lo>0 or p.hi<0:
                    return [dict(**rec,derivative=p.pair())]
            if r-l<=step and a["Q"].lo>0:
                return [dict(**rec,P=a["P"].pair(),Q=a["Q"].pair(),x=a["x"].pair())]
        except (ArithmeticError,ValueError):
            if j>=17:
                raise
        demand(j<18,"unresolved")
        m = (l+r)//2
        return check(l,m,j+1)+check(m,r,j+1)
    cells = check(left,right)
    contiguous(cells,"T",left,right)
    # A point rejected by positive slope still beats the anchor if it is on
    # the rising side; it cannot itself be an interior maximum.
    kept = [s for s in cells if "P" in s]
    demand(kept,"no maximum")
    def join(k):
        return I(min(scaled(s[k][0]) for s in kept),max(scaled(s[k][1]) for s in kept))
    bounds = {k:join(k).pair() for k in ("T","P","Q","x")}
    bounds[key][0] = fmt(max(val,scaled(bounds[key][0])))
    return dict(anchor=anchor,trial=trial[key].pair(),bounds=bounds,
                step=fmt(step),kept=len(kept),cells=cells)


def run():
    f = Family()
    files = [FIELD/"cover.json",*f.files]
    info = provenance(CODE,files)
    demand(verified(files[0])["passed"],"middle verification")
    rows = []
    for d,t,u in CASES:
        c = Section(f,pt(d))
        p = bound(c,"P",t,S//32000)
        q = bound(c,"Q",u,S//32000)
        distance = box(q["bounds"]["T"])-box(p["bounds"]["T"])
        demand(distance.lo>0,"separation")
        rows.append(dict(delta=d,P=p,Q=q,distance=distance.pair()))
        print(d,p["bounds"]["T"],q["bounds"]["T"],distance.pair(),
              len(p["cells"]),len(q["cells"]),flush=True)
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,rows=rows,
                scope="Use together with frost for T<=1/12. No uniqueness of peaks.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
