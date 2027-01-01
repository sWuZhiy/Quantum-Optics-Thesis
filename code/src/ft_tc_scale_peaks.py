"""Separate the maxima of the order-parameter jump and latent heat without fitting."""
import argparse
from pathlib import Path

from ft_tc_scale_field import Field,box,pm,point,rem,power,X,provenance
from ft_tc_scale_series import mid,root
from ft_tc_enclosure import I,fmt,scaled
from ft_tc_global_report import write
from ft_tc_rectangle import contiguous
from ft_tc_open_trace import demand
from ft_tc_upper_join import verified


def observables(field,t):
    s=field.at(t)
    # All values are conditional on the interior of the coexistence line.
    x=root(I(0,X.hi),s.rx,s.rxx)
    m=s.alpha+s.gain(x)
    rt=s.rt(x)
    rxx=s.rxx(x)
    a,f,v,w,z=s.jets
    beta=t.inv()
    rxt=-f.d-x*(2*v.d+x*(3*w.d+4*x*z.d))+pm((point(".6")+beta)*rem(x,1))
    rtt=-a.dd-x*(f.dd+x*(v.dd+x*(w.dd+x*z.dd)))+pm(2*power(beta,3)/point(".6")*rem(x,0))
    dx=-rxt/rxx
    d2=rtt+rxt*dx
    phi2=x*m
    heat=t*x*rt
    slopes=dict(phi=dx*m+x*rt,Q=x*rt+t*(dx*rt+x*d2),
                ratio=(rt+t*d2)/m-t*rt*rt/(m*m))
    return dict(T=t,g=1/(4*m.sqrt()),phi=phi2.sqrt(),Q=heat,ratio=t*rt/m,
                **{"d_"+k:v for k,v in slopes.items()})


def separate(field,edges):
    start=box(edges[0]["T"]).lo
    end=box(edges[1]["T"]).hi
    cells=[]
    def visit(l,r,k):
        t=I(l,r)
        loc=observables(field,t)
        if (loc["d_ratio"].lo<=0 or
            (k<17 and not (loc["d_phi"].sign() and loc["d_Q"].sign()))):
            demand(k<20,"unresolved monotonicity")
            m=(l+r)//2
            visit(l,m,k+1)
            visit(m,r,k+1)
        else:
            cells.append({k:q.pair() for k,q in loc.items()})
    visit(start,end,0)
    contiguous(cells,"T",start,end)
    peaks={}
    for name in ("phi","Q"):
        key="d_"+name
        undecided=[i for i,r in enumerate(cells) if not box(r[key]).sign()]
        a,b=min(undecided),max(undecided)
        demand(0<a<=b<len(cells)-1 and all(box(z[key]).lo>0 for z in cells[:a])
               and all(box(z[key]).hi<0 for z in cells[b+1:]),"peak bracket")
        def hull(col):
            values=[box(r[col]) for r in cells[a:b+1]]
            return I(min(v.lo for v in values),max(v.hi for v in values))
        t=hull("T")
        lo=observables(field,mid(t))[name].lo
        demand(box(edges[0]["T"]).hi<t.lo<=t.hi<box(edges[1]["T"]).lo,"boundary")
        peaks[name]=dict(T=t.pair(),g=hull("g").pair(),value=I(lo,hull(name).hi).pair())
    demand(box(peaks["phi"]["T"]).hi<box(peaks["Q"]["T"]).lo and
           box(peaks["Q"]["g"]).hi<box(peaks["phi"]["g"]).lo,"overlapping peaks")
    return dict(cells=cells,peaks=peaks,ratio_slope_lower=fmt(
                min(box(rec["d_ratio"]).lo for rec in cells)))


def run(folder):
    files=[folder/"field.json",folder/"scaling.json"]
    data,scan=map(verified,files)
    field=Field(data)
    demand(scan["passed"] and data["audit"]==field.audit(),"input cover")
    out=separate(field,scan["ends"])
    return dict(**provenance(("scale_peaks","scale_field","scale_series","rectangle",
                      "enclosure","global_report","open_trace","upper_join"),files),
                passed=True,delta=scan["delta"],**out)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args=ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data=run(args.input.resolve())
    print(len(data["cells"]),data["peaks"])
    write(args.output,data)
