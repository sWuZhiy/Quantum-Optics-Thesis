"""Combine the zero-temperature baseline, cold bounds and two reference heights."""
from ft_tc_return_field import (SET,BASE,Family,Section,pt,fmt,box,verified,write,
                               Path,provenance,demand,scaled,I,contiguous,G,evaluate,
                               TEMP,mid,S,ONE,argparse)
from ft_tc_low_peaks import pair

PREV = BASE.parent/"2027-01-02-ft-tc-excess"
FILES = [BASE/"ice/cold.json",PREV/"zero/zero.json",PREV/"outer/ring390.json",
         PREV/"outer/bridge.json",PREV/"outer/heat.json"]
NAMES = (*SET,"low_peaks","return_witness")


def reference(zero,d):
    # Intersect estimates from both available anchor fields, including all
    # five zero-temperature derivative slabs needed between anchor and box.
    slopes = [box(v["dP0"]) for v in zero["strips"][:5]]
    slope = I(min(s.lo for s in slopes),max(s.hi for s in slopes))
    lo,hi = [],[]
    for v in zero["rows"]:
        a = box(v["delta"])
        if a.lo not in (G.lo,G.hi):
            continue
        p = box(v["P0"])+slope*(d-a)
        lo.append(p.lo)
        hi.append(p.hi)
    demand(len(lo)==2 and slope.hi<0,"zero baseline")
    return I(max(lo),min(hi))


def trial(f,d):
    c = Section(f,d)
    return [evaluate(c.on(pt(t))) for t in (".125",".132",".142",".15")]


def run():
    f = Family()
    files = [*f.files,*FILES]
    info = provenance(NAMES,files)
    ice,zero,ring,bridge,heat = map(verified,FILES)
    demand(all(v["passed"] for v in (ice,zero,ring,bridge,heat)),"support")
    contiguous(ice["rows"],"delta",G.lo,G.hi)
    contiguous(zero["strips"][:5],"delta",G.lo,G.hi)
    rows = []
    for i,cold in enumerate(ice["rows"]):
        d = box(cold["delta"])
        try:
            p0 = reference(zero,d)
            u,a,b,q = trial(f,d)
            chip = u["P"]-pt(cold["P_max"])
            heatdiff = q["Q"]-pt(cold["abs_Q_max"])
            delta = [chip, heatdiff, a["P"]-p0, p0-b["P"]]
            demand(min(v.lo for v in delta)>0,"comparison "+str([v.pair() for v in delta]))
            rows.append(dict(delta=d.pair(),P0=p0.pair(),P_boundary=u["P"].pair(),
                        Q_boundary=q["Q"].pair(),margins=[fmt(v.lo) for v in delta],
                        checks=list(map(pair,(u,a,b,q)))))
        except (ArithmeticError,ValueError) as e:
            raise ArithmeticError(str(d.pair())) from e
        if i%10==0:
            print(i,flush=True)
    demand(info==provenance(NAMES,files),"drift")
    return dict(**info,passed=True,delta=G.pair(),temperatures=[".125",".132",".142",".15"],
                rows=rows,scope="Includes x<=.06. Requires the recorded far-field bounds.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    write(parser.parse_args().output,run())
