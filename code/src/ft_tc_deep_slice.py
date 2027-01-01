"""Global coupling onsets along six fixed-temperature cuts at T=0.125.

The lower bound on the optimized R from an interior trial is carried into
the large-field test. This avoids assuming that R<alpha outside the cut.
"""
import argparse
from math import comb, factorial
from pathlib import Path

from ft_tc_deep_slice_nodes import LABELS, T, BETA, RADIUS, HC, LOG, STEP, MODULES, contour
from ft_tc_enclosure import I, S, ZERO, fmt, scaled
from ft_tc_global import exponential, ingredients
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import box, point, power, pm, provenance
from ft_tc_scale_series import root, mid, intersect
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

CUTS = (".00115",".00145",".0021",".0041",".0052",".00545")
END = scaled("1.6")
N = 7
DEGREE = 40


def pair(row):
    return {k:v.pair() for k,v in row.items()}


def remainder(x,j):
    r,u = HC*HC,I(x.hi)
    demand(0<=x.lo<=x.hi<r.lo and 0<=j<=2,"domain")
    return sum((comb(j,i)*(factorial(N)//factorial(N-i))*factorial(j-i)
                *power(u,N-i)/power(r-u,1+j-i) for i in range(j+1)),ZERO)/power(r,N)


def envelope(row,cut):
    """Unique optimizer on [0,cut], and a trial value below the true maximum."""
    a,at = ([box(z) for z in row[k]] for k in ("a","a_T"))
    demand(len(a)==len(at)==N and a[1].hi<0 and a[2].lo>0,"local signs")
    def value(x,j=0,thermal=False):
        y = ZERO
        c = at if thermal else a
        for i in range(N-1,j-1,-1):
            y = x*y-c[i]*(factorial(i)//factorial(i-j))
        factor = LOG*(1+BETA/RADIUS if thermal else T)
        return y+pm(factor*remainder(x,j))
    domain = I(0,cut.hi)
    curvature,edge = value(domain,2),value(cut,1)
    demand(curvature.hi<0 and edge.hi<0,"optimizer not resolved "+row["delta"])
    x = root(domain,lambda u:value(u,1),lambda u:value(u,2))
    trial = mid(x)
    A = I(value(trial).lo)
    demand((A+a[0]).lo>0 and x.lo>0 and x.hi<cut.lo and not value(x,1).sign(),
           "trial gain and stationary bracket")
    m0 = value(trial)+value(x,1)*(x-trial)
    m = intersect(value(x),I(A.lo,m0.hi))
    g = 1/(4*m.sqrt())
    P = x*m
    rt = value(x,thermal=True)
    Q = T*x*rt
    height = -2*value(I(0,x.hi),2)*power(x,3)/27
    demand(rt.lo>0 and height.lo>0,"temperature orientation or barrier")
    return dict(cut=cut,Rxx=curvature,Rx_end=edge,x=x,trial=trial,A=A,alpha=-a[0],
                M=m,Rt=rt,g=g,g_local=1/(4*(-a[0]).sqrt()),P=P,phi=P.sqrt(),Q=Q,
                barrier=height,N_thermal=T/height)


def panels(d,A):
    """Fixed target L=exp(beta*A*x), third-moment Schur shift theta=x, q=2."""
    z = ingredients(T,d,DEGREE)
    demand(A.lo>z["a"].hi and (A*A*16*I(END)).lo>S,"reference or far-field tail")
    L,x = exponential(BETA*A,DEGREE),z["x"]
    W = 4*L-4*x-z["xv"]
    y = L-x
    def entry(i,j):
        a,b,c,e = [m[i][j] for m in z["m"]]
        C = y*y*((L if i==j else 0)-a)-(L-2*x)*b-c
        return W*C-4*(e-2*x*c+x*x*b)
    u,v,w = entry(0,0),entry(0,1),entry(1,1)
    # Only the constant vanishes. For A>alpha the linear term is positive.
    det = (u*w-v*v).exact_zeros(1)
    lead = 16*z["gap"]*BETA*(A-z["a"])
    demand(det.t[1].lo>0 and not (det.t[1]-lead).sign(),"shifted leading term")
    L0 = z["L"]
    ring = z["ring"]-L0*L0*L0+L*L*L
    return dict(W=W,shift=y,trace=u+w,det=det),ring


def cover(d,A,cut):
    polys,ring = panels(d,A)
    def visit(l,r,depth):
        x = I(l,r)
        margin = ring.interval(x)
        if margin.lo>0:
            return [dict(x=x.pair(),ring=fmt(margin.lo))]
        z = {k:v.interval(x,int(k=="det")).lo for k,v in polys.items()}
        if min(z.values())>0:
            return [dict(x=x.pair(),schur={k:fmt(v) for k,v in z.items()})]
        demand(depth<24,"unresolved crossing "+str(x.pair()))
        m = (l+r)//2
        return visit(l,m,depth+1)+visit(m,r,depth+1)
    return visit(cut.lo,END,0)


def audit(cells,cut):
    contiguous(cells,"x",cut.lo,END)
    for row in cells:
        demand(("ring" in row)!=("schur" in row),"ambiguous test")
        if "ring" in row:
            demand(scaled(row["ring"])>0,"periodic margin")
        else:
            demand(all(scaled(row["schur"][k])>0 for k in ("W","shift","trace","det")),
                   "Schur margin")


def run(path):
    files = [path]
    names = (*MODULES,"deep_slice","global","rectangle","scale_series","upper_join")
    src = provenance(names,files)
    data = verified(path)
    demand(data["hashes"]==provenance(MODULES)["hashes"] and
           (data["T"],data["order"],data["degree"])==(fmt(T.lo),N,300) and
           all(scaled(data[k])==v.lo for k,v in (("h_radius",HC),("beta_radius",RADIUS),
               ("log_max",LOG),("beta_step",STEP))),"node convention")
    rows = []
    prev = None
    for label,lim,rec in zip(LABELS,CUTS,data["rows"],strict=True):
        d,cut = point(label),point(lim)
        demand(label==rec["delta"] and contour(d)==rec["contour"],"contour")
        check = sextic_box(T,d)
        demand(all(not (box(rec["a"][j])-check[k]).sign()
                   for j,k in enumerate(("a2","a4","a6"))),"sextic consistency")
        z = envelope(rec,cut)
        cells = cover(d,z["A"],cut)
        audit(cells,cut)
        if prev:
            demand(all(z[k].lo>prev[k].hi for k in ("P","phi","Q","barrier")),"ordering")
        else:
            base = z
        ratios = {k:z[k]/base[k] for k in ("P","phi","Q","barrier","N_thermal")}
        rows.append(dict(delta=label,values=pair(z),ratio_to_first=pair(ratios),cells=cells))
        print(label,len(cells),z["P"].pair(),flush=True)
        prev = z
    demand(src["hashes"]==provenance(names,files)["hashes"],"source drift")
    return dict(**src,passed=True,T=fmt(T.lo),degree=DEGREE,field_end=fmt(END),cases=rows,
                q="2",theta_over_x="1",scope="Thermodynamic coupling onset at T=0.125 only. "
                "No thermal topology below Delta=0.4 or finite-size readout guarantee.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.input.resolve()))
