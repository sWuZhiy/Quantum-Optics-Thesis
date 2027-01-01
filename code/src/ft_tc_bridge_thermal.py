"""Certified fixed-g thermal reentry, using two global exclusions and a Kubo jet.

No root signs are taken from the independent high-precision control.
Temperatures outside [0.10,0.601] are addressed separately in the theory.
"""
import argparse
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, ONE, Jet, scaled, fmt
from ft_tc_sextic_box import sextic_box
from ft_tc_open_trace import demand
from ft_tc_global_report import ROOT, write, sha
from ft_tc_rectangle import contiguous
from ft_tc_upper_join import verified
import ft_tc_bridge_hot as hot

D = I(scaled(".40024"),scaled(".40026"))
G = I(scaled(".54776"),scaled(".54777"))
T = (".10", ".1196", ".36", ".601")
COLD = ROOT/"results"/"runs"/"2027-01-01-ft-tc-global"


def point(v):
    return I(scaled(v))


def box(v):
    return I(*map(scaled,v))


def cost(g):
    return 1/(16*g*g)


def response(t,d):
    """Return -a2, its physical T derivative and second derivative (outward)."""
    demand(t.lo>0 and d.lo>0 and d.hi<scaled(".8"), "invalid probe")
    beta = Jet(t,ONE).inv()
    j4 = point(".8")
    w = (-beta*((j4+d)/2)).exp()
    v = (-beta*d).exp()
    # Unit principal vector is (1,b)/sqrt(1+b^2) in the down,up ordering.
    b = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    lam = 1+w*b

    def kernel(e):
        return (1-(-beta*e).exp())/e
    numerator = kernel(j4+d) + 2*b*w*kernel(d) + b*b*v*v*kernel(j4-d)
    return numerator/(4*lam*lam*(1+b*b))


def alpha_range(t,d):
    # Tighten the natural interval by integrating the derivative from the midpoint.
    a = response(t,d)
    mid = I((t.lo+t.hi)//2)
    slope = response(mid,d).v + a.d*(t-mid)
    return I(max(a.v.lo,slope.lo),min(a.v.hi,slope.hi))


def slabs(lo,hi,d,g,mode):
    """Bound each derivative or lower the SR margin on every temperature slab."""
    out = []
    def visit(a,b,depth=0):
        interval = I(a,b)
        if mode == "middle":
            z = alpha_range(interval,d)-cost(g)
        else:
            z = response(interval,d).d*(1 if mode=="cold" else -1)
        if z.lo>0:
            out.append(dict(T=interval.pair(),positive=z.pair()))
            return
        demand(depth<28, "temperature undecided "+str((mode,interval.pair(),z.pair())))
        m = (a+b)//2
        visit(a,m,depth+1)
        visit(m,b,depth+1)
    visit(lo,hi)
    contiguous(out,"T",lo,hi)
    return out


def itinerary(d=D,g=G,edges=T):
    demand(D.lo<=d.lo<=d.hi<=D.hi and scaled(".54773")<=g.lo<=g.hi<=G.hi, "outside band")
    ends = [alpha_range(point(t),d)-cost(g) for t in edges]
    demand([z.sign() for z in ends]==[-1,1,1,-1],"edge margins")
    strips = {mode: slabs(scaled(a),scaled(b),d,g,mode)
              for a,b,mode in zip(edges[:-1],edges[1:],["cold","middle","hot"],strict=True)}
    # At higher T, Z_N(h)/Z_N(0) <= cosh(beta*h/2)^N.
    demand(scaled(edges[-1]) > (2*g*g).hi,"hot tail not attached")
    return dict(edge_T=edges, edge_alpha_minus_cost=[z.pair() for z in ends],
                hot_tail_start=(2*g*g).pair(),strips=strips,
                positive_min={k:fmt(min(scaled(z["positive"][0]) for z in v))
                              for k,v in strips.items()})


def isolate(d,g,index,digits=30):
    """Bisect using only the closed form; both ends keep their strict signs."""
    a,b = map(scaled,T[2*index:2*index+2])
    target = 1 if index else -1
    def sign(t):
        return (response(I(t),d).v-cost(g)).sign()
    demand((sign(a),sign(b))==(target,-target),"root bracket")
    while b-a>10**(60-digits):
        m = (a+b)//2
        sig = sign(m)
        demand(sig!=0,"ambiguous thermal root")
        if sig==target:
            a=m
        else:
            b=m
    t=I(a,b)
    z=response(t,d)
    c=sextic_box(t,d)
    demand(not (c["a2"]+z.v).sign() and z.d.sign()==-target and c["a4"].lo>0,
           "magnetic response or root signs")
    slope=(-target*z.d)/(32*g*g*c["a4"])
    return dict(T=t.pair(), signs=[sign(a),sign(b)],a4=c["a4"].pair(),
                alpha_T=z.d.pair(),phi2_slope=slope.pair())


def local_witnesses(check):
    rows=[]
    for sample in check["rows"]:
        d,g=map(point,(sample["delta"],check["g"]))
        demand(d.lo in (D.lo,D.hi) and g.lo==G.lo,"wrong independent coordinates")
        crossings=[]
        for i,r in enumerate(sample["high"]["crossings"]):
            v=isolate(d,g,i)
            from fractions import Fraction
            for key,ref in (("T","T"),("a4","a4"),("phi2_slope","conditional_phi_squared_slope_abs")):
                l,u=map(Fraction,v[key])
                demand(l<=Fraction(r[ref])<=u,"independent discrepancy "+key)
            crossings.append(v)
        demand(len(crossings)==2,"missing root")
        rows.append(dict(delta=fmt(d.lo),g=fmt(g.lo),crossings=crossings))
    demand({scaled(r["delta"]) for r in rows}=={D.lo,D.hi}, "incomplete endpoints")
    return rows


def refine_lower(d,lo,hi):
    """Refine the lower quartic zero (orientation + to -)."""
    from ft_tc_enclosure import quartic_box
    def F(t):
        return quartic_box(I(t),d).v
    a,b=map(scaled,(lo,hi))
    demand(F(a).lo>0 and F(b).hi<0,"cold signs")
    while b-a>10**30:
        m=(a+b)//2
        y=F(m).sign()
        demand(y,"uncertain cold F")
        if y==1:
            a=m
        else:
            b=m
    t=I(a,b)
    z=response(t,d)
    p=sextic_box(t,d)
    g=1/(4*z.v.sqrt())
    # fourth root of the coefficient of phi^4 in the equilibrium amplitude law
    amplitude=(z.d/(3*p["a6"])).sqrt().sqrt()/(4*g)
    demand(not (p["a2"]+z.v).sign() and not p["a4"].sign() and z.d.lo>0 and p["a6"].lo>0,
           "tricritical signs")
    return dict(T=t.pair(),g=g.pair(),a6=p["a6"].pair(),alpha_T=z.d.pair(),
                phi_amplitude=amplitude.pair(),edge_F=[F(a).pair(),F(b).pair()])


def switching(check):
    # This second band spans the order change *along* a temperature path.
    ds=[".40024",".400241"]
    gs=[".54773",".54777"]
    d,g=map(box,(ds,gs))
    plan=itinerary(d,g,(".10",".13",".36",".601"))
    # F increases with Delta in the replayed cold chart, each slice has one minimum.
    # At every Delta the lower zero is in (.1196,.121), the upper one above .13.
    signs=[sextic_box(point(t),I(x))["a4"] for t,x in
           ((".1196",d.lo),(".121",d.hi),(".13",d.hi))]
    demand([v.sign() for v in signs]==[1,-1,-1],"wrong lower crossing")
    margins=[alpha_range(point(t),d)-cost(point(k)) for t,k in
             ((".121",".54775"),(".1196",".54776"))]
    demand([v.sign() for v in margins]==[-1,1],"threshold band")
    controls=[dict(delta=v,**refine_lower(point(v),".1196",".121")) for v in ds]
    for r in controls:
        demand(scaled(".54775")<box(r["g"]).lo<box(r["g"]).hi<scaled(".54776"),
               "g switch")
    # Here the zero of the quadratic term is provably too late.
    ctrl=check["negative_control"]
    demand(point(ctrl["delta"]).lo==d.lo and point(ctrl["g"]).lo==g.lo,"control")
    a,b=map(scaled,(".1256",".13"))
    def sign(t):
        return (response(I(t),I(d.lo)).v-cost(I(g.lo))).sign()
    demand((sign(a),sign(b))==(-1,1),"control bracket")
    while b-a>10**30:
        m=(a+b)//2
        y=sign(m)
        demand(y,"uncertain spinodal")
        if y==1:
            b=m
        else:
            a=m
    tc=I(a,b)
    f=sextic_box(tc,I(d.lo))["a4"]
    from fractions import Fraction
    demand(f.hi<0 and Fraction(a,S)<=Fraction(ctrl["low_root"]["T"])<=Fraction(b,S),
           "spinodal discrepancy")
    return dict(delta=ds,g=gs,plan=plan,edge_F=[v.pair() for v in signs],
                threshold_tests=[v.pair() for v in margins],tricritical=controls,
                example_spinodal=dict(T=tc.pair(),a4=f.pair(),delta=ds[0],g=gs[0]),
                scope="Below switch: finite-displacement entry exists strictly before local loss. "
                      "Its uniqueness and entropy jump are not assumed.")


def run(folder):
    files=[folder/k for k in ("joined.json","hot.json","thermal-check.json")]
    joined,warm,check=map(verified,files)
    demand(joined["passed"] and all(f.relative_to(ROOT).as_posix() in joined["hashes"]
           for f in (COLD/"summary.json",COLD/"rectangle.json")), "missing cold proof")
    low=verified(COLD/"summary.json")
    line,=(r for r in low["widths"] if r.get("delta")=="0.40024")
    demand(box(line["left"]).lo>scaled(T[1]) and box(line["right"]).lo>box(line["left"]).hi,
           "cold exit")
    demand(warm["bounds"]==[".36",".601",".40024",".40026"] and
           scaled(warm["g_max"])==G.hi and warm["analytic"]==hot.bounds()
           and (warm["q"],warm["c"],warm["x_end"])==(hot.Q,hot.C,hot.END)
           and warm["grid"]==[hot.NB,hot.ND] and warm["degree"]==hot.DEGREE and
           warm["hashes"]==hot.sources(), "warm domain or budget")
    hot.audit(warm["cells"])
    witness=local_witnesses(check)
    band=itinerary()
    switch=switching(check)
    files+=[Path(__file__).resolve().with_name("ft_tc_"+name+".py") for name in
            ("bridge_thermal","bridge_hot","bridge_join","upper_join","enclosure",
             "sextic_box","rectangle","global_report","open_trace")]
    return dict(seed=None,base=subprocess.check_output(["git","rev-parse","HEAD"],
                cwd=ROOT,text=True).strip(),J="-0.2",omega="1",passed=True,
                hashes={p.relative_to(ROOT).as_posix():sha(p) for p in files},
                delta=D.pair(),g=G.pair(),plan=band,rows=witness,switch=switch,
                scope="Equilibrium NP/SR membership for T>=0.10, no internal SR classification.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result=run(args.input.resolve())
    print(result["plan"]["positive_min"],result["switch"]["tricritical"])
    write(args.output,result)
