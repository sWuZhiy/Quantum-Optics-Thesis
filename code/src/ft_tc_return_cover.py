"""Compare all temperatures to the observed peaks without assuming unimodality."""
from ft_tc_return_witness import (NAMES, Section, Family, BASE, Path, TEMP, G, pt, I,
    fmt, box, mid, verified, write, demand, provenance, scaled, evaluate, contiguous, argparse)
from ft_tc_return_field import optical_slope

WITNESS = BASE/"field/witness.json"
LEFT,RIGHT = map(scaled,(".132",".142"))


def tile(c,t,p0,q):
    s = c.on(t)
    u = evaluate(s)
    b = dict(T=t.pair(), x=u["x"].pair(), v=u["v"].pair())
    b.update({k:fmt(u[k].lo) for k in ("gv","curvature","top","outside")})
    if t.hi<=RIGHT:
        demand(u["Q"].hi<q,"Q")
        b["Q_upper"] = fmt(u["Q"].hi)
    if t.lo>=RIGHT and u["P"].hi<p0:
        b["P_upper"] = fmt(u["P"].hi)
    elif t.lo>=LEFT:
        slope = optical_slope(s,u)
        demand(slope.hi<0,"slope")
        b["Pt"] = fmt(slope.hi)
    return b


def section(f,rows):
    d = box([rows[0]["delta"][0],rows[-1]["delta"][1]])
    c = Section(f,d)
    p0 = min(box(r["P0"]).lo for r in rows)
    q = min(box(r["Q_boundary"]).lo for r in rows)
    def visit(l,h,depth=0):
        try:
            return [tile(c,I(l,h),p0,q)]
        except (ArithmeticError,ValueError) as e:
            if depth>=7:
                raise ArithmeticError(str((d.pair(),I(l,h).pair(),e))) from e
            m = (l+h)//2
            return visit(l,m,depth+1)+visit(m,h,depth+1)
    edges = [TEMP.lo,*map(scaled,(".075",".09",".11",".125")),LEFT,RIGHT,
             *map(scaled,(".15",".16",".17")),TEMP.hi]
    cells = [z for l,h in zip(edges,edges[1:]) for z in visit(l,h)]
    contiguous(cells,"T",TEMP.lo,TEMP.hi)
    return dict(delta=d.pair(),P0_lower=fmt(p0),Q_lower=fmt(q),cells=cells)


def run():
    f = Family()
    data = verified(WITNESS)
    demand(data["passed"] and data["delta"]==G.pair(),"source")
    files = [*f.files,WITNESS]
    meta = provenance((*NAMES,"return_cover"),files)
    def group(rows):
        try:
            out = section(f,rows)
            print(out["delta"],len(out["cells"]),flush=True)
            return [out]
        except ArithmeticError:
            if len(rows)==1:
                raise
            n = len(rows)//2
            return group(rows[:n])+group(rows[n:])
    rows = data["rows"]
    full = [v for i in range(0,len(rows),10) for v in group(rows[i:i+10])]
    contiguous(full,"delta",G.lo,G.hi)
    demand(meta==provenance((*NAMES,"return_cover"),files),"input drift")
    return dict(**meta,passed=True,delta=G.pair(),T=TEMP.pair(),rows=full,
                scope="Continuous comparison, cold and hot seams audited separately.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
