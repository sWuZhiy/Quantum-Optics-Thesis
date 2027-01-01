"""Temperature derivatives on the two stronger fixed-field windows."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response
from ft_tc_deep_slice_nodes import BETA, RADIUS, HC, LOG, T, contour
from ft_tc_enclosure import I, ZERO, S, fmt, quartic_box
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_pair_trace import trace
from ft_tc_scale_field import point, power, pm, provenance, box
from ft_tc_scale_series import intersect
from ft_tc_sextic_box import sextic_box
from ft_tc_upper_join import verified

EPS = point("1e-6")
BAND = T+pm(EPS)
WIDE = point(".8")
FIELD = point(".23")
CODE = ("deep_slice_band","deep_slice_nodes","bridge_thermal","open_trace","global_report",
        "enclosure","pair_trace","scale_field","scale_series","sextic_box","upper_join")


def wide_contour(d):
    """Separate, wider inverse-temperature disk for the low coefficients alone."""
    b = BETA-WIDE
    h = (BETA+WIDE)*FIELD/b
    w,v = (-b*(point(".4")+d/2)).exp(),(-b*d).exp()
    den = (b*(point(".4")+d)).exp()
    z0,z1,z2 = [trace(b,d,x,y) for x,y in ((ZERO,ZERO),(h,ZERO),(h,h))]
    off = (z1-z0)/den
    diag = ((z2-2*z1+z0)/den).sqrt()
    gap = (point(".4")-v-w)*(point(".6")-diag)-off
    eps = point(".0005")
    zero = eps*(1-eps-v)-w*w
    demand(min(zero.lo,off.lo,gap.lo)>0 and diag.hi<point(".6").lo
           and (LOG.exp()*point(".6")*(1-eps)).lo>S,"wide spectral separation")
    return dict(b=fmt(b.lo),h=fmt(h.hi),gap=fmt(gap.lo),zero=fmt(zero.lo))


def coefficients(row,d):
    """Bound a_k and a_k,T on BAND with beta Taylor remainders."""
    demand(contour(d)==row["contour"],"local contour")
    proof = wide_contour(d)
    b = BAND.inv()
    db = b-BETA
    q = I(db.mag())/WIDE
    a,at = [],[]
    for k,(first,grad) in enumerate(zip(row["a"],row["a_T"],strict=True),1):
        c = box(first)
        v = -box(grad)/(BETA*BETA)
        M = LOG/((BETA-WIDE)*power(FIELD,2*k))
        a.append(c+v*db+pm(M*q*q/(1-q)))
        bound = v+pm(M/WIDE*q*(2-q)/power(1-q,2))
        if k==2:
            bound = intersect(bound,v+db*quartic_box(BAND,d,"beta").dd)
        if k==3:
            # Central second difference for the coefficient of (beta-8)^2.
            h = point("1e-6")
            l,r = [sextic_box(1/y,d)["a6"] for y in (BETA-h,BETA+h)]
            s = h/WIDE
            v2 = (l+r-2*c)/(2*h*h)+pm(M*s*s/(WIDE*WIDE*(1-s*s)))
            bound = intersect(bound,v+2*db*v2+pm(M/WIDE*q*q*(3-2*q)/power(1-q,2)))
        derivative = -b*b*bound
        if k==1:
            derivative = intersect(derivative,-response(BAND,d).d)
        at.append(derivative)
    return a,at,proof


def band(rec,row):
    label = rec["delta"]
    demand(label==row["delta"],"section")
    d = point(label)
    cut = box(rec["values"]["cut"])
    kappa = box(rec["values"]["kappa"])
    a,at,proof = coefficients(row,d)
    n = len(a)
    x,r = I(0,cut.hi),HC*HC
    b = BAND.inv()
    rad = RADIUS-I((b-BETA).mag())
    demand(n==rec["order"] and rad.lo>0 and r.lo>cut.hi,"remainder domain")
    E = power(cut,n)/(power(r,n)*(r-cut))
    Ex = E*(n/cut+1/(r-cut))
    Exx = E*(n*(n-1)/(cut*cut)+2*n/(cut*(r-cut))+2/power(r-cut,2))
    c = rt = rxt = ZERO
    for j in range(n-1,-1,-1):
        rt = x*rt-at[j]
        if j:
            rxt = x*rxt-j*at[j]
        if j>=2:
            c = x*c+j*(j-1)*a[j]
    bnd = LOG*(1+b/rad)
    c += pm(LOG*BAND*Exx)
    rt += pm(bnd*E)
    rxt += pm(bnd*Ex)
    grad = rt+x*rxt
    demand(c.lo>0 and grad.lo>0 and rt.lo>0,"derivative signs")
    return dict(delta=label,cut=fmt(cut.lo),b=c.pair(),Rt=rt.pair(),grad=grad.pair(),
                Rxt=rxt.pair(),kappa=kappa.pair(),wide_contour=proof,
                entropy_dt=(kappa*cut/point(".7")).pair(),
                a=[z.pair() for z in a],a_T=[z.pair() for z in at])


def run(folder):
    files = [folder/k for k in ("slice_refined.json","slice_nodes.json","slice_more.json")]
    src = provenance(CODE,files)
    fine,coarse,more = map(verified,files)
    demand(fine["passed"] and fine["T"]==coarse["T"]==more["T"]==fmt(T.lo)
           and point(".7").exp().lo>2*S,"temperature or entropy")
    cases = []
    for rec in fine["cases"]:
        row, = [r for r in [*coarse["rows"],more]
                if r["delta"]==rec["delta"] and len(r["a"])==rec["order"]]
        cases.append(band(rec,row))
    return dict(**src,passed=True,T=BAND.pair(),cases=cases,beta_radius=fmt(WIDE.lo),
                h_radius=fmt(FIELD.lo),scope="Local derivatives. kappa applies only at T=.125.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    opt = cli.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    write(opt.output,run(opt.input.resolve()))
