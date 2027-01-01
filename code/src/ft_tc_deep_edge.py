"""Zero-field edge and low-T limit near Delta=0.4. No global onset claim."""
import argparse
from decimal import Decimal, localcontext
from pathlib import Path

from ft_tc_bridge_thermal import point, response
from ft_tc_deep_edge_rings import (F, EDGE, LOW_T, enclose, residues, quartic, leading,
                                   scaled_correction, zero_quartic)
from ft_tc_enclosure import I, ONE, Jet, scaled, fmt, quartic_box
from ft_tc_global_report import write
from ft_tc_low_surface import contour
from ft_tc_low_window import threshold
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import pm, power, provenance
from ft_tc_sextic_box import sextic_box

MODULES = ("deep_edge","deep_edge_rings","bridge_thermal","enclosure","upper_bounds",
           "global_report","low_surface","pair_trace","low_window","open_trace",
           "rectangle","scale_field","scale_series","sextic_box")
FIELDS = ("0.40005","0.40002","0.40001","0.4")
LEFT,RIGHT = enclose(F(20,3)),enclose(1/LOW_T)
SEAMS = (LEFT.lo,scaled("7.75"),scaled("8.25"),RIGHT.hi)


def pairs(row):
    return {k:v.pair() for k,v in row.items()}


def topology(d):
    """Control zero, the entire semi-infinite cold interval, and 0.06<=T<=0.15."""
    scale,z = scaled_correction(d)
    f0 = enclose(zero_quartic(d))
    # beta*exp(-A*beta) decreases once A*beta>1.
    demand((2*EDGE+d)>LOW_T and scale.hi<0,"cold asymptote")
    lower = f0+scale*I(0,(RIGHT*z).hi)
    demand((lower.lo>0 if d>EDGE else f0.lo==f0.hi==0),"low-temperature sign")
    vals = [quartic(b,d).v for b in (LEFT,point("8"),RIGHT)]
    demand([v.sign() for v in vals]==[1,-1,1 if d>EDGE else -1],"quartic orientation")
    rows = []
    def visit(lo,hi,j,depth):
        beta = I(lo,hi)
        p = quartic(beta,d)
        value = p.dd if j==1 else p.d
        if value.sign()==(-1 if j==0 else 1):
            rows.append(dict(beta=beta.pair(),order=2 if j==1 else 1,partial=value.pair()))
            return
        demand(depth<16,"quartic derivative")
        m = (lo+hi)//2
        visit(lo,m,j,depth+1)
        visit(m,hi,j,depth+1)
    for j in range(3):
        visit(SEAMS[j],SEAMS[j+1],j,0)
    contiguous(rows,"beta",SEAMS[0],SEAMS[-1])
    return dict(a4_zero=f0.pair(),scaled_cold=scale.pair(),cold_bound=lower.pair(),
                signs=[v.pair() for v in vals],tiles=rows)


def root(d,lower):
    """Bracket with the two-ring identities and verify with Markov path sums."""
    l,r = (scaled("8"),RIGHT.hi) if lower else (LEFT.lo,scaled("8"))
    orient = 1 if lower else -1
    for _ in range(36):
        m = (l+r)//2
        y = quartic(I(m),d).v.sign()
        demand(y,"warmup sign")
        if y==orient:
            r = m
        else:
            l = m
    t,signs = threshold(enclose(d),I(l,r).inv().pair(),orient)
    f = quartic(t.inv(),d)
    demand([quartic(I(i).inv(),d).v.sign() for i in (t.lo,t.hi)]==[orient,-orient] and
           f.d.sign()==orient,"ring bracket")
    a = response(t,enclose(d))
    g = 1/(4*a.v.sqrt())
    return dict(T=t.pair(),g_local=g.pair(),F_beta=f.d.pair(),signs=signs)


def compare(d):
    matches = []
    for probe in (".06",".08",".125",".141",".15"):
        t = point(probe)
        a = quartic(t.inv(),d)
        b = quartic_box(t,enclose(d),"beta")
        vals = [a.v-b.v,a.d-b.d,a.dd-b.dd]
        demand(all(not z.sign() for z in vals),"independent path mismatch")
        matches.append(dict(T=probe,errors=[v.pair() for v in vals]))
    return matches


def probe(d):
    """Fixed T=1/8, compare sextic local projections including the heat derivative."""
    beta,radius,h = point("8"),point(".16"),point(".243")
    t = beta.inv()
    # On the complex beta disk, the same trace comparison holds for all d>=.4.
    gap = contour(beta-radius,h*(beta+radius)/(beta-radius))
    M = point(".512")/((beta-radius)*power(h,6))
    f = quartic(beta,d)
    a = response(t,enclose(d))
    v = sextic_box(t,enclose(d))
    demand(f.v.hi<0 and not (f.v-v["a4"]).sign() and
           not (a.v+v["a2"]).sign() and v["a6"].lo>0,"probe coefficients")
    v = v["a6"]
    def slope(step):
        lo,hi = [sextic_box(1/y,enclose(d))["a6"] for y in (beta-step,beta+step)]
        r = step/radius
        err = M*r*r/(radius*(1-r*r))
        return (hi-lo)/(2*step)+pm(err)
    dv = slope(point("1e-10"))
    demand(not (slope(point("1e-8"))-dv).sign(),"sextic derivative")
    x = -f.v/(2*v)
    M6 = a.v+v*x*x
    heat = t*x*(a.d+beta*beta*x*(f.d+x*dv))
    barrier = 4*v*x*x*x/27
    demand(min(heat.lo,barrier.lo)>0,"probe observables")
    return dict(contour=gap,**pairs(dict(T=t,alpha=a.v,F=f.v,v=v,v_beta=dv,x=x,
               P=x*M6,phi=(x*M6).sqrt(),Q=heat,barrier=barrier,N_thermal=t/barrier)))


def edge_slope(t):
    """Right derivative of the local coupling width at Delta=0.4."""
    d = enclose(EDGE)
    f = quartic(t.inv(),EDGE)
    td = t*t*quartic_box(t,d,"delta").d/f.d
    # Kubo formula, with a Jet on Delta at fixed temperature.
    D = Jet(d,ONE)
    b = t.inv()
    j = point(".8")
    w,v = (-(D+j)*b/2).exp(),(-D*b).exp()
    y = 2*w/(1-v+((1-v)*(1-v)+4*w*w).sqrt())
    def kernel(e):
        return (1-(-e*b).exp())/e
    a = (kernel(j+D)+2*y*w*kernel(D)+y*y*v*v*kernel(j-D))/(4*(1+w*y)*(1+w*y)*(1+y*y))
    check = response(t,d)
    demand(not (a.v-check.v).sign(),"Kubo value")
    right = 1/(4*(d+j).sqrt())
    g = 1/(4*a.v.sqrt())
    left = -8*power(g,3)*(a.d+check.d*td)
    demand((right-left).hi<0,"width slope")
    return pairs(dict(T_plus_delta=td,alpha_delta=a.d,g_upper_delta=right,
                      g_lower_delta=left,width_delta=right-left))


def approach(k):
    """Witness one local root approaching T=0. Logs are diagnostics only."""
    delta = F(1,10**k)
    d = EDGE+delta
    with localcontext() as ctx:
        ctx.prec = 44
        L = k*Decimal(10).ln()
        leading = L+L.ln()+Decimal("4.8").ln()
    center = enclose(F(leading)/(2*EDGE+d))
    l,r = (center+pm(point("2"))).lo,(center+pm(point("2"))).hi
    def value(i):
        return quartic(I(i),d).v
    demand(value(l).hi<0<value(r).lo,"cold witness signs")
    for _ in range(44):
        m = (l+r)//2
        y = value(m).sign()
        demand(y,"cold witness bisection")
        if y<0:
            l=m
        else:
            r=m
    b = I(l,r)
    derivative = quartic(b,d).d
    demand(derivative.lo>0,"witness simplicity")
    return dict(delta_offset=str(delta),beta=b.pair(),T=b.inv().pair(),
                F_ends=[value(i).pair() for i in (l,r)],F_beta=derivative.pair(),
                asymptotic_diagnostic=str(leading),
                beta_gap_from_diagnostic=(enclose(2*EDGE+d)*(b-center)).pair())


def case(label):
    d = F(label)
    signs = topology(d)
    low = root(d,True) if d>EDGE else None
    high = root(d,False)
    g0 = enclose(2*EDGE+d).sqrt()/2
    upper = I(*map(scaled,low["g_local"])) if low else g0
    lower = I(*map(scaled,high["g_local"]))
    return dict(delta=label,topology=signs,T_minus=low,T_plus=high,
                leading=[str(z) for z in leading(d)],checks=compare(d),probe=probe(d),
                residues={str(n):[list(map(str,row)) for row in residues(n,d)] for n in (3,4)},
                **pairs(dict(g0=g0,g_upper=upper,g_lower=lower,width=upper-lower)))


def run():
    src = provenance(MODULES)
    rows = []
    for label in FIELDS:
        row = case(label)
        print(label,"tiles",len(row["topology"]["tiles"]),"width",row["width"][0],flush=True)
        rows.append(row)
    def metrics(z):
        return {k:I(*map(scaled,z["width"] if k=="width" else z["probe"][k]))
                for k in ("width","P","phi","Q","barrier","N_thermal")}
    base = metrics(rows[0])
    for j,z in enumerate(rows):
        current = metrics(z)
        if j:
            prev = metrics(rows[j-1])
            demand(all((v-prev[k]).sign()==(-1 if k=="N_thermal" else 1)
                       for k,v in current.items()),"ordering")
        z["ratio_to_first"] = pairs({k:v/base[k] for k,v in current.items()})
    slope = edge_slope(I(*map(scaled,rows[-1]["T_plus"]["T"])))
    witnesses = [approach(k) for k in (10,20,30)]
    demand(src["hashes"]==provenance(MODULES)["hashes"],"source drift")
    return dict(**src,passed=True,cases=rows,right_derivative=slope,witnesses=witnesses,
                temperature=["0",".15"],cold_edge=str(LOW_T),seams=[fmt(i) for i in SEAMS],
                scope="Local a4 roots only. Fixed-T sextic projections without a higher-order "
                      "error bound, global coexistence check, or finite-system interpretation.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run())
