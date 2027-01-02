"""Refine the absolute heat-peak window by comparison with the T=.178 trial."""
from ft_tc_threshold_strip_contrast import (Q_START,Q_END,Family,Section,box,I,S,
        scaled,fmt,contiguous,verified,demand,FIELD,evaluate,provenance,write,Path,argparse,G)
from ft_tc_threshold_strip_branch import CODE as BASE

CODE=(*BASE,"threshold_strip_window")
L,R=scaled(".17"),scaled(".19")
BANDS=(("early",Q_START,L),("peak",L,R),("late",R,Q_END))


def refine(f,part,kind,l,h):
    d=I(box(part[0]["delta"]).lo,box(part[-1]["delta"]).hi)
    c=Section(f,d)
    p=I(min(box(v["P0"]).lo for v in part),max(box(v["P0"]).hi for v in part))
    q=min(box(v["data"][2]["Q"]).lo for v in part)
    def tile(a,b,k=0):
        t=I(a,b)
        try:
            value=evaluate(c.on(t),False)
            if kind=="peak":
                fraction=value["P"]/p
                if 10*fraction.lo>3*S and 20*fraction.hi<17*S:
                    return [dict(T=t.pair(),P=value["P"].pair(),ratio=fraction.pair())]
            elif value["Q"].mag()<q:
                return [dict(T=t.pair(),Q=value["Q"].pair())]
        except (ValueError,ArithmeticError):
            pass
        demand(k<7,"unresolved "+str((kind,d.pair(),t.pair())))
        m=(a+b)//2
        return tile(a,m,k+1)+tile(m,b,k+1)
    try:
        cells=tile(l,h)
        contiguous(cells,"T",l,h)
        return [dict(delta=d.pair(),P0=p.pair(),Qmin=fmt(q),cells=cells)]
    except ArithmeticError:
        if len(part)==1:
            raise
        m=len(part)//2
        return refine(f,part[:m],kind,l,h)+refine(f,part[m:],kind,l,h)


def run():
    f=Family()
    files=[FIELD/(key+".json") for key in ("witness","contrast","branch")]+f.files
    info=provenance(CODE,files)
    w,t,b=map(verified,files[:3])
    demand(w["passed"] and t["passed"] and b["passed"] and
           t["T_Q_open"]==I(Q_START,Q_END).pair() and w["temperatures"][2]==".178"
           and b["delta"]==w["delta"]==t["delta"]==G.pair(),"proof joins")
    rows=w["rows"]
    contiguous(rows,"delta",G.lo,G.hi)
    result={}
    for kind,l,h in BANDS:
        panels=[]
        for i in range(0,len(rows),10):
            panels.extend(refine(f,rows[i:i+10],kind,l,h))
            if i%100==0:
                print(kind,i,len(panels),flush=True)
        contiguous(panels,"delta",G.lo,G.hi)
        result[kind]=panels
    ratios=[box(y["ratio"]) for r in result["peak"] for y in r["cells"]]
    whole=I(min(v.lo for v in ratios),max(v.hi for v in ratios))
    demand(whole.lo>0 and whole.hi<S and info==provenance(CODE,files),"interval and provenance")
    return dict(**info,passed=True,delta=G.pair(),T_Q_open=I(L,R).pair(),
                gap_gt=fmt(L-scaled(t["T_P_lt"])),P_fraction=whole.pair(),**result,
                scope="All absolute heat maxima; no uniqueness assumed.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
