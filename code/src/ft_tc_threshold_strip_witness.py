"""Lower bounds at two trial temperatures and the two sides of a return."""
from ft_tc_threshold_strip_field import (BASE,FIELD,SET,box,Family,Section,pt,I,S,G,fmt,scaled,
        evaluate,verified,provenance,write,demand,Path,contiguous,argparse)
from ft_tc_low_peaks import pair

NAMES = (*SET,"low_peaks","threshold_strip_witness")
LEFT,RIGHT = scaled(".12"),scaled(".146")
PROBES = (".12",".146",".178")


def run():
    f=Family()
    source=FIELD/"cold.json"
    files=[source,*f.files]
    info=provenance(NAMES,files)
    a=verified(source)
    demand(a["passed"] and a["beta_min"]==11,"cold input")
    contiguous(a["rows"],"delta",G.lo,G.hi)
    rows=[]
    for i,line in enumerate(a["rows"]):
        d=box(line["delta"])
        p0=box(line["P0"])
        def at(d,k=0):
            a=evaluate(Section(f,d).on(pt(PROBES[0])))
            if a["P"].lo>p0.hi:
                return a,[d.pair()]
            demand(k<5,"positive trial in "+str(d.pair()))
            m=(d.lo+d.hi)//2
            u,l=at(I(d.lo,m),k+1)
            v,h=at(I(m,d.hi),k+1)
            return {key:I(min(u[key].lo,v[key].lo),max(u[key].hi,v[key].hi))
                    for key in u},l+h
        positive,pieces=at(d)
        z=[positive]+[evaluate(Section(f,d).on(pt(t))) for t in PROBES[1:]]
        margins=[z[0]["P"].lo-p0.hi,p0.lo-z[1]["P"].hi,
                 z[2]["Q"].lo-scaled(a["uniform"]["absQ"])]
        demand(min(margins)>0 and min(u["x"].lo for u in z)>0,"witness "+str((i,margins)))
        rows.append(dict(delta=d.pair(),pieces=pieces,P0=p0.pair(),margins=list(map(fmt,margins)),
                         data=[pair({k:u[k] for k in ("x","v","P","Q")}) for u in z]))
        if i%40==0: print(i,flush=True)
    demand(info==provenance(NAMES,files),"drift")
    return dict(**info,passed=True,rows=rows,delta=G.pair(),temperatures=PROBES,
                scope="Field and heat witnesses. Must also exclude larger fields.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    write(p.parse_args().output,run())
