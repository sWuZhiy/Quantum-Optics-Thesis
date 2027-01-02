"""Tighten the common separation, without presuming the extrema move monotonically."""
import argparse
from pathlib import Path
from ft_tc_descent_field import (SET,pt,fmt,box,scaled,provenance,write,demand,FIELD,verified,
                                 Family,Section,evaluate,optical_slope,TEMP,I,S,contiguous)


CODE = (*SET,"descent_distance","descent_sharp")
PEND,QL = map(scaled,(".123",".163"))


from ft_tc_descent_distance import exclude


def run():
    f = Family()
    files = [FIELD/"distance.json",FIELD/"witness.json",*f.files]
    info = provenance(CODE,files)
    g,w = map(verified,files[:2])
    demand(g["passed"] and g["gap"]=="0.036" and w["passed"] and w["temperatures"][3]==".165","anchors")
    out = []
    def slab(rows):
        d = I(box(rows[0]["delta"]).lo,box(rows[-1]["delta"]).hi)
        c = Section(f,d)
        q = min(box(row["data"][3]["Q"]).lo for row in rows)
        domains = [(PEND,scaled(".124"),"P"),(scaled(".16"),QL,"Q")]
        try:
            data = []
            for l,h,mode in domains:
                def pieces(l,h,j=0):
                    try:
                        return exclude(c,q,l,h,mode)
                    except ArithmeticError:
                        if len(rows)>1 or j>=3:
                            raise
                        m = (l+h)//2
                        return pieces(l,m,j+1)+pieces(m,h,j+1)
                cells = pieces(l,h)
                contiguous(cells,"T",l,h)
                data.append(cells)
            out.append(dict(delta=d.pair(),Qmin=fmt(q),slope=data[0],early=data[1]))
        except ArithmeticError:
            if len(rows)==1:
                raise
            k=len(rows)//2
            slab(rows[:k])
            slab(rows[k:])
    for i in range(0,len(w["rows"]),4):
        slab(w["rows"][i:i+4])
        print(i,len(out),flush=True)
    contiguous(out,"delta",scaled(".38"),scaled(".39"))
    demand(info==provenance(CODE,files),"source drift")
    return dict(**info,passed=True,rows=out,gap=fmt(QL-PEND),
                scope="All global peak pairs on the indicated d strip, no uniqueness claim.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",required=True,type=Path)
    write(ap.parse_args().output,run())
