"""Two temperature windows shared by a continuum of longitudinal fields."""
from ft_tc_return_witness import (NAMES,reference,PREV,BASE,Family,Section,verified,scaled,pt,box,
    I,fmt,G,demand,contiguous,evaluate,provenance,write,Path,argparse)
from ft_tc_scale_series import intersect

CODE = (*NAMES,"return_windows")
FIELD = BASE/"field"
INPUT = [FIELD/(name+".json") for name in ("response","witness","join")]
INPUT.extend([PREV/"near/across.json",PREV/"zero/zero.json"])
WIDTH = pt(".0002")
START, END = pt(".136"),pt(".142")


def admit(left,right):
    demand(left.lo>scaled(".00001") and right.hi<-scaled(".00001"),"readout margin")
    return dict(early=left.pair(),late=right.pair())


def upper(row):
    # Use the earlier certified endpoint differences and the full derivative hull.
    cells = [r for r in row["cells"] if box(r["T"]).hi<=END.hi]
    contiguous(cells,"T",START.lo,END.hi)
    v = [box(r["Pt"]) for r in cells]
    slope = I(min(s.lo for s in v),max(s.hi for s in v))
    demand(slope.hi<0,"old sign")
    u = box(row["at136"])+slope*I(0,WIDTH.hi)
    v = box(row["at142"])-slope*I(0,WIDTH.hi)
    return dict(delta=row["delta"],slope=slope.pair(),**admit(u,v))


def lower(f,row,anchors,zero):
    d = box(row["delta"])
    here = [r for r in anchors if d.lo<=box(r["delta"]).lo<d.hi]
    contiguous(here,"delta",d.lo,d.hi)
    rows = []
    for v in here:
        first = evaluate(Section(f,box(v["delta"])).on(START),False)["P"]-box(v["P0"])
        rows.append(first)
    early = I(min(k.lo for k in rows),max(k.hi for k in rows))
    late = [box(k["checks"][2]["P"])-box(k["P0"]) for k in here]
    late = I(min(k.lo for k in late),max(k.hi for k in late))
    cells = row["rows"]
    contiguous(cells,"T",scaled(".132"),END.hi)
    a = [box(k["along"]) for k in cells]
    slope = I(min(s.lo for s in a),max(s.hi for s in a))
    demand(slope.hi<0,"sign")
    # Sharpen the early lower bound with the warmest endpoint when necessary.
    u = early+slope*I(0,WIDTH.hi)
    w = late-slope*I(0,WIDTH.hi)
    checks = []
    if u.lo<=scaled(".000012"):
        for z in here:
            subdivide(f,zero,box(z["delta"]),checks)
        contiguous(checks,"delta",d.lo,d.hi)
        u = intersect(u,I(min(box(k["E"]).lo for k in checks),early.hi))
    return dict(delta=d.pair(),slope=slope.pair(),refined=checks,**admit(u,w))


def subdivide(f,zero,d,out,level=0):
    p0 = reference(zero,d)
    y = evaluate(Section(f,d).on(START+WIDTH),False)["P"]-p0
    if y.lo<=scaled(".000012") and level<4:
        m = (d.lo+d.hi)//2
        subdivide(f,zero,I(d.lo,m),out,level+1)
        subdivide(f,zero,I(m,d.hi),out,level+1)
        return
    out.append(dict(delta=d.pair(),P0=p0.pair(),E=y.pair()))


def run():
    f = Family()
    files = [*f.files,*INPUT]
    info = provenance(CODE,files)
    resp,wit,join,old,zero = map(verified,INPUT)
    demand(all(r["passed"] for r in (resp,wit,join,old,zero)),"inputs")
    demand(wit["temperatures"]==[".125",".132",".142",".15"],"late temperature")
    contiguous(zero["strips"][:5],"delta",G.lo,G.hi)
    contiguous(resp["rows"],"delta",G.lo,G.hi)
    contiguous(wit["rows"],"delta",G.lo,G.hi)
    rows = [lower(f,row,wit["rows"],zero) for row in resp["rows"]]
    rows.extend(upper(row) for row in old["rows"])
    contiguous(rows,"delta",G.lo,scaled(".398"))
    pos = min(box(k["early"]).lo for k in rows)
    neg = max(box(k["late"]).hi for k in rows)
    print(fmt(pos),fmt(neg),flush=True)
    demand(info==provenance(CODE,files),"input drift")
    return dict(**info,passed=True,delta=["0.39","0.398"],rows=rows,
                early=[fmt(START.lo),fmt((START+WIDTH).hi)],late=[fmt((END-WIDTH).lo),fmt(END.hi)],
                lower=fmt(pos),upper=fmt(neg),
                scope="Infinite chain. Requires retuning to the actual coexistence line.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
