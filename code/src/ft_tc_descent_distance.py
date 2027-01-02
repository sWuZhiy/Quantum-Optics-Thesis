"""Uniform peak separation using only slopes near the optical peak and values for heat."""
import argparse
from pathlib import Path
from ft_tc_descent_field import (SET,pt,fmt,box,scaled,provenance,write,demand,FIELD,verified,
                                 Family,Section,evaluate,optical_slope,TEMP,I,S,contiguous)


CODE = (*SET,"descent_distance")
PEND,QL,QR = map(scaled,(".124",".16",".19"))


def exclude(c,q,l,h,mode,j=0):
    t = I(l,h)
    try:
        s = c.on(t)
        a = evaluate(s)
        if mode=="P":
            u = optical_slope(s,a)
            if u.hi<0:
                return [dict(T=t.pair(),Pt=fmt(u.hi))]
        elif a["Q"].mag()<q:
            return [dict(T=t.pair(),Qabs=fmt(a["Q"].mag()))]
    except (ArithmeticError,ValueError):
        pass
    if j==6:
        raise ArithmeticError(str((c.d.pair(),mode,t.pair(),fmt(q))))
    m=(l+h)//2
    return exclude(c,q,l,m,mode,j+1)+exclude(c,q,m,h,mode,j+1)


def run():
    f = Family()
    files = [FIELD/"cover.json",FIELD/"witness.json",*f.files]
    info = provenance(CODE,files)
    g,w = map(verified,files[:2])
    demand(g["passed"] and w["passed"] and w["temperatures"][3]==".165","anchors")
    out = []
    def slab(rows):
        d = I(box(rows[0]["delta"]).lo,box(rows[-1]["delta"]).hi)
        c = Section(f,d)
        q = min(box(row["data"][3]["Q"]).lo for row in rows)
        domains = [(PEND,scaled(".128"),"P"),(scaled(".142"),QL,"Q"),(QR,TEMP.hi,"Q")]
        try:
            data = []
            for l,h,mode in domains:
                cells = exclude(c,q,l,h,mode)
                contiguous(cells,"T",l,h)
                data.append(cells)
            out.append(dict(delta=d.pair(),Qmin=fmt(q),slope=data[0],early=data[1],late=data[2]))
        except ArithmeticError:
            if len(rows)==1:
                raise
            k=len(rows)//2
            slab(rows[:k])
            slab(rows[k:])
    for i in range(0,len(w["rows"]),10):
        slab(w["rows"][i:i+10])
        print(i,len(out),flush=True)
    contiguous(out,"delta",scaled(".38"),scaled(".39"))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,rows=out,gap=fmt(QL-PEND),
                scope="All global peak pairs on the indicated d strip, no uniqueness claim.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    write(ap.parse_args().output,run())
