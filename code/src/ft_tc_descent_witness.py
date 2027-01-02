"""Lower bounds at two trial temperatures and the two sides of a return."""
from ft_tc_descent_field import (BASE,FIELD,SET,box,Family,Section,pt,I,S,G,fmt,scaled,
        evaluate,verified,provenance,write,demand,Path,contiguous,argparse)
from ft_tc_low_peaks import pair

NAMES = (*SET,"descent_witness","low_peaks")
LEFT,RIGHT = scaled(".128"),scaled(".142")
PROBES = (".12",".128",".142",".165")


def run():
    f=Family()
    source=FIELD/"cold.json"
    files=[source,*f.files]
    info=provenance(NAMES,files)
    a=verified(source)
    demand(a["passed"] and a["beta_min"]==12,"cold input")
    contiguous(a["rows"],"delta",G.lo,G.hi)
    rows=[]
    for i,line in enumerate(a["rows"]):
        d=box(line["delta"])
        c=Section(f,d)
        p0=box(line["P0"])
        z=[evaluate(c.on(pt(t))) for t in PROBES]
        margins=[z[0]["P"].lo-p0.hi,z[1]["P"].lo-p0.hi,p0.lo-z[2]["P"].hi,
                 z[3]["Q"].lo-scaled(a["uniform"]["absQ"])]
        demand(min(margins)>0,"witness "+str((i,margins)))
        rows.append(dict(delta=d.pair(),P0=p0.pair(),margins=list(map(fmt,margins)),
                         data=[pair({k:u[k] for k in ("x","v","P","Q")}) for u in z]))
        if i%40==0: print(i,flush=True)
    demand(info==provenance(NAMES,files),"drift")
    return dict(**info,passed=True,rows=rows,delta=G.pair(),temperatures=PROBES,
                scope="Field and heat witnesses. Must also exclude larger fields.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    write(p.parse_args().output,run())
