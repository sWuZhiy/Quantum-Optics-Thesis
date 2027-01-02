"""Compare all fields and all temperatures; no assumption of a single peak."""
from ft_tc_descent_witness import (NAMES,LEFT,RIGHT,BASE,FIELD,box,Family,Section,pt,I,S,G,fmt,
    scaled,evaluate,verified,provenance,write,demand,Path,contiguous,argparse,PROBES)
from ft_tc_descent_field import optical_slope, TEMP, X
from ft_tc_descent_far import LEVELS, LABELS

CODE = (*NAMES,"descent_far","descent_cover")
CUT = list(map(scaled,(".09",".1",".11",".12")))+[LEFT,RIGHT]+list(map(scaled,(".15",".16",".165",".18",".2",".21")))


def support(d,b):
    """Maximum needed lift over both axes. No continuity of the price in beta."""
    points = list(map(pt,LABELS))
    i, = [k for k in range(3) if points[k].lo<=d.lo and d.hi<=points[k+1].hi]
    t = (d-points[i])/(points[i+1]-points[i])
    candidates = [(b*(a[i]+(a[i+1]-a[i])*t)/10**6).hi
                  for l,r,a in LEVELS if scaled(l)<=b.hi and scaled(r)>=b.lo]
    return max(candidates)


def tile(c,t,p,q):
    s = c.on(t)
    a = evaluate(s)
    v = support(c.d,s.b)
    demand(a["v"].lo>=v,"linear price "+str((c.d.pair(),t.pair(),a["v"].pair(),fmt(v))))
    rec = dict(T=t.pair(),x=a["x"].pair(),v=a["v"].pair(),support=fmt(v))
    rec.update({k:fmt(a[k].lo) for k in ("gv","curvature","top","outside")})
    if t.hi<=RIGHT:
        demand(a["Q"].mag()<q,"heat")
        rec["Q"] = a["Q"].pair()
        rec["reserve"] = fmt(q-a["Q"].mag())
    if t.lo>=RIGHT and a["P"].hi<p:
        rec["P_upper"]=fmt(a["P"].hi)
    elif t.lo>=LEFT:
        slope=optical_slope(s,a)
        demand(slope.hi<0,"slope "+str((c.d.pair(),t.pair(),slope.pair())))
        rec["Pt"]=slope.pair()
    return rec


def slab(f,part):
    d=I(box(part[0]["delta"]).lo,box(part[-1]["delta"]).hi)
    c=Section(f,d)
    q=min(box(v["data"][3]["Q"]).lo for v in part)
    p=min(box(v["P0"]).lo for v in part)
    def visit(l,h,k=0):
        try:
            return [tile(c,I(l,h),p,q)]
        except (ArithmeticError, ValueError) as e:
            if k>=7:
                raise ArithmeticError(str((d.pair(),I(l,h).pair(),str(e)))) from e
            m=(l+h)//2
            return visit(l,m,k+1)+visit(m,h,k+1)
    edges=[TEMP.lo,*CUT,TEMP.hi]
    cells=[v for l,h in zip(edges,edges[1:]) for v in visit(l,h)]
    contiguous(cells,"T",TEMP.lo,TEMP.hi)
    return dict(delta=d.pair(),Qmin=fmt(q),P0min=fmt(p),cells=cells)


def panels(f,rows):
    def group(part):
        try:
            return [slab(f,part)]
        except ArithmeticError:
            if len(part)==1:
                raise
            m=len(part)//2
            return group(part[:m])+group(part[m:])
    out=[]
    for i in range(0,len(rows),10):
        out.extend(group(rows[i:i+10]))
        print(i,len(out),len(out[-1]["cells"]),flush=True)
    contiguous(out,"delta",G.lo,G.hi)
    return out


def run():
    f=Family()
    inputs=[FIELD/"cold.json",FIELD/"witness.json",BASE/"outer/heat.json",BASE/"outer/far.json"]
    files=[*f.files,*inputs]
    info=provenance(CODE,files)
    low,w,hot,far=map(verified,inputs)
    demand(all(z["passed"] for z in (low,w,hot,far)),"inputs")
    for z in (low,w,hot):
        demand(z["delta"]==G.pair(),"field range")
    demand(tuple(w["temperatures"])==PROBES and low["beta_min"]==12
           and hot["beta"]==["0","9/2"] and far["beta"]==["4.5","12"]
           and far["x_min"]==fmt(X.hi) and tuple(far["anchors"])==LABELS
           and far["levels"]==[[l,h,list(v)] for l,h,v in LEVELS],"seams")
    for z in (w,low):
        contiguous(z["rows"],"delta",G.lo,G.hi)
    for a,b in zip(w["rows"],low["rows"],strict=True):
        demand(a["delta"]==b["delta"] and a["P0"]==b["P0"] and
               min(map(scaled,a["margins"]))>0,"temperature witnesses")
    rows=panels(f,w["rows"])
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,rows=rows,T=TEMP.pair(),delta=G.pair(),
                scope="All extrema compared to witnesses, uniqueness only of the return in the window.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
