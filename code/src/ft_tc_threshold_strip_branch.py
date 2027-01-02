"""Sign of the partial pressure derivative along the return and peak window."""
from ft_tc_threshold_strip_contrast import (CODE as NAMES, Q_START,Q_END,FIELD,HEAT,LEFT,RIGHT,
    TEMP,Family,Section,G,I,S,fmt,box,scaled,evaluate,verified,demand,provenance,
    write,contiguous,Path,argparse)

CODE=(*NAMES,"threshold_strip_branch")
FINAL=scaled(".20")
FLOOR=scaled(".000001")
XMIN=scaled(".001")


def branch(f,panel):
    d=box(panel["delta"])
    c=Section(f,d)
    def visit(l,h,k=0,old=None):
        t=I(l,h)
        try:
            a=old if old is not None else evaluate(c.on(t),False)
            if a["x"].lo>XMIN and a["Q"].lo>FLOOR:
                return [dict(T=t.pair(),x=a["x"].pair(),Q=a["Q"].pair(),reused=old is not None)]
        except (ArithmeticError, ValueError):
            pass
        demand(k<8,"sign at "+str((d.pair(),t.pair())))
        m=(l+h)//2
        return visit(l,m,k+1)+visit(m,h,k+1)
    cells=[]
    for cell in panel["cells"]:
        t=box(cell["T"])
        l,h=max(LEFT,t.lo),min(FINAL,t.hi)
        if h>l:
            pairs={name:box(cell[name]) for name in ("x","Q")}
            cells.extend(visit(l,h,old=pairs))
    contiguous(cells,"T",LEFT,FINAL)
    anchors=[evaluate(c.on(I(s)),False)["M"] for s in (LEFT,Q_START,Q_END)]
    lo,hi=anchors[1]/anchors[0],anchors[2]/anchors[0]
    ratio=I(lo.lo,hi.hi)
    demand(ratio.lo>S and 100*ratio.hi<101*S,"price change "+str((d.pair(),ratio.pair())))
    return dict(delta=d.pair(),M=[v.pair() for v in anchors],growth=ratio.pair(),cells=cells)


def run():
    f=Family()
    files=[FIELD/"cover.json",FIELD/"contrast.json",*f.files]
    info=provenance(CODE,files)
    full,tight=map(verified,files[:2])
    demand(full["passed"] and tight["passed"] and tight["T_Q_open"]==I(Q_START,Q_END).pair()
           and full["delta"]==G.pair()==tight["delta"] and Q_END<=FINAL,"input domains")
    panels=[branch(f,row) for row in full["rows"]]
    contiguous(panels,"delta",G.lo,G.hi)
    low=min(box(row["growth"]).lo for row in panels)
    high=max(box(row["growth"]).hi for row in panels)
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,delta=G.pair(),T=I(LEFT,FINAL).pair(),rows=panels,
                x_gt=fmt(XMIN),Q_gt=fmt(FLOOR),growth=I(low,high).pair(),
                scope="Increasing M on [.12,.20]; M ratio at every heat peak relative to T=.12.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
