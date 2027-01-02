"""A strictly positive *fractional* lower bound on the optical effect.

Uses the all-field .12 witness and its cold slope bound. If needed, tighten
only the upper side of the ground maximizer using seven-site inertia.
"""
import os
if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key]="1"
from ft_tc_threshold_strip_cold import (NAMES as COLD, F, interval, isqrt, PAD, STOP,
    trial, support, ground7, centre, np)
from ft_tc_threshold_strip_witness import (NAMES, FIELD, Family, Section, box, evaluate,
    verified, scaled, pt, I, S, G, fmt, provenance, write, contiguous, demand, argparse, Path)

CODE = tuple(dict.fromkeys((*COLD,*NAMES,"threshold_strip_gain")))
GAIN = F(".001")


def frame(a,b,slope):
    t = centre((a+b)/2)
    h = F(isqrt(int(t*10**14)),10**7)
    demand(0<h*h<STOP,"finite trial")
    vec,r,s = trial((a+b)/2,h)
    edges = [support(y,h,r,s) for y in (a,b)]
    u = t+(F(".000205") if (b-a)>=F(".0000125") else F(".000182"))
    checks = [ground7(y,u,STOP,-7*z[1]) for y,z in zip((a,b),edges)]
    return dict(h=str(h),vector=vec,E7=[str(z[0]) for z in edges],m=[str(z[1]) for z in edges],
                upper_x=str(u),checks=checks,P0_upper=fmt(interval(u*slope).hi))


def certify(f,cold,warm):
    demand(cold["delta"]==warm["delta"] and cold["P0"]==warm["P0"],"reference")
    d = box(cold["delta"])
    H = 1+GAIN
    slope = max(map(F,cold["slope"]))+PAD
    def visit(l,r,level=0):
        dom=I(l,r)
        if level==0:
            p = box(warm["data"][0]["P"])
            record=dict(P0_upper=cold["P0"][1])
        else:
            p=evaluate(Section(f,dom).on(pt(".12")),False)["P"]
            record=frame(F(l,S),F(r,S),slope)
        upper=scaled(record["P0_upper"])
        if p.lo>upper*H:
            demand(upper>0,"relative denominator")
            return [dict(delta=dom.pair(),P=p.pair(),**record,
                         fraction_lower=fmt(interval(F(p.lo,upper)-1).lo))]
        demand(level<4,"increase unresolved "+str((dom.pair(),p.pair(),fmt(upper))))
        m=(l+r)//2
        return visit(l,m,level+1)+visit(m,r,level+1)
    rows=visit(d.lo,d.hi)
    contiguous(rows,"delta",d.lo,d.hi)
    return rows


def run():
    f=Family()
    inputs=[FIELD/"cold.json",FIELD/"witness.json"]
    files=[*f.files,*inputs]
    info=provenance(CODE,files)
    a,b=map(verified,inputs)
    demand(a["passed"] and b["passed"] and b["temperatures"][0]==".12" and
           a["beta_min"]==11 and G.pair()==a["delta"]==b["delta"],"input scan")
    rows=[]
    for i,(c,w) in enumerate(zip(a["rows"],b["rows"],strict=True)):
        rows.extend(certify(f,c,w))
        if i%40==0:
            print(i,len(rows),flush=True)
    contiguous(rows,"delta",G.lo,G.hi)
    demand(info==provenance(CODE,files),"drift")
    return dict(**info,passed=True,numpy=np.__version__,rows=rows,delta=G.pair(),
                Tmin=".12",relative_goal=str(GAIN),
                scope="Positive contrast at T=.12. Requires a separate global pressure check.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
