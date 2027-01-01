"""A fixed two-coupling protocol for the photon jump. No phase labels per shot."""
import argparse
from math import comb, isfinite
from pathlib import Path
from statistics import median

from ft_tc_deep_series import Long, CODE
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, pm, power, provenance
from ft_tc_scale_series import mid
from ft_tc_upper_join import verified

GAIN = point(".0002")
BUFFER = point(".00033")
HITS = 101
GRID = 10**9
TARGETS = (".02",".05")
SOURCES = (*CODE,"deep_sides")


def measured(below,above):
    """Unsorted equilibrium quadrature shots at the two prescribed couplings."""
    def value(values):
        x = list(values)
        if len(x)!=HITS or not all(map(isfinite,x)):
            raise ValueError("require one complete set of finite readings")
        return median(y*y for y in x)
    return value(above)-value(below)


def station(chart,z):
    """Uniform derivative brackets for either cold-arc peak."""
    t,g,x,p = [box(z[k]) for k in ("T","g","x","P")]
    region = I(0,chart.cut.hi)
    cap = point("1e-7")
    tab = chart.at(t+pm(cap))
    c = -tab.val(region,2)
    rt = I(tab.val(region,0,1).mag())+chart.cut*I(tab.val(region,1,1).mag())
    # R(T',X and beyond) < R(T',0). Apply the temperature allowance below.
    return dict(t=t,g=g,x=x,p=p,cut=chart.cut,c=c,rt=rt,cap=cap,
                gap=I(c.lo)*x*x/2,tail_t=rt)


def setup(v,tol):
    """Design boxes around rounded settings, not the unknown exact g."""
    t,g,x,p,cut,c,rt,cap,gap,tail_t = (v[key] for key in
        ("t","g","x","p","cut","c","rt","cap","gap","tail_t"))
    b,B = I(c.lo),I(c.hi)
    unit = b*x*x
    aim = I((unit*tol*point(".19")).lo)
    dg = I((8*g*g*g*aim).lo)
    dt = I(min(cap.lo,(aim/(8*rt)).lo))
    nominal = mid(t)
    tdev = dt-I((nominal-t).mag())
    actual = t+pm(dt)
    center = mid(g)
    low,high = [center+j*dg+pm(2*dg/5) for j in (-1,1)]
    demand(0<low.lo<=low.hi<g.lo<=g.hi<high.lo and tdev.lo>0 and actual.lo>S//10,
           "settings")
    def shift(u):
        # Difference of reciprocal squares, retain the common g.
        return (u-g)*(g+u)/(16*g*g*u*u)
    d1,d2 = -shift(low),shift(high)
    wmin = I(min(d1.lo,d2.lo))-dt*rt
    wmax = I(max(d1.hi,d2.hi))+dt*rt
    eps,move = 2*wmin/unit,wmax/unit
    far = 2*(gap-dt*tail_t-I(max(d1.hi,d2.hi)))/unit
    rate = b*power(x,3)/(2*actual)
    a = I(rate.lo)
    ratio = B/b
    demand(min(eps.lo,far.lo,a.lo)>0 and move.hi<point(".02").lo
           and 105*x.hi<100*cut.lo and ratio.hi<point("1.4").lo,"controlled wells")
    # Displacements in units of sqrt(P), allowing for an independent gain.
    def factor(u):
        return (1+pm(GAIN))*g/u
    e0 = tol/20
    ec = e0.sqrt()/factor(low)-BUFFER
    em = ONE-(1-tol+e0).sqrt()/factor(high)-BUFFER
    ep = (1+tol).sqrt()/factor(high)-(1+move).sqrt()-BUFFER
    demand(min(ec.lo,em.lo,ep.lo)>0 and em.hi<S//20,"detector band")
    blur = 4*actual*p*power(g/high,2)*BUFFER*BUFFER
    # Positive lower interval of width .4/sqrt(A) at one minimum.
    upper = (ratio*point("1.05")+2*move)*point("4.3")
    demand(upper.hi<7*S,"lower integral")
    gt = I(((1/(2*actual)).exp()*(1+point("1e-20"))).hi)
    total = gt*2*(ONE/point(".4375")+2+1/far.sqrt())
    return dict(g_lo=low,g_hi=high,center=center,offset=dg,half_width=2*dg/5,
                T=nominal,T_half_width=tdev,wmin=wmin,wmax=wmax,
                coefficient=a,eps=I(eps.lo),move=I(move.hi),far=I(far.lo),gain=GAIN,
                ec=I(ec.lo),em=I(em.lo),ep=I(ep.lo),blur=I(blur.lo),gt=gt,total=total)


def error(w,n):
    scale = n*w["coefficient"]
    if scale.lo<500*S or n*w["blur"].lo<32*S:
        return None
    def exp_neg(z):
        demand(z.lo>=0,"exponent")
        return (-I(min(32*S,z.lo))).exp()
    def tail(k,distance):
        # Both signs. One half-Gaussian per sign.
        return point("1.78")*exp_neg(scale*k*distance*distance)/k.sqrt()
    # |v| <= .75. On the high-g side D-m also has a constant gap there.
    C = point(".4375")
    cold_center = tail(power(point(".9375"),2),w["ec"])+tail(C*C,ONE/4)
    hot_center = 2/C*exp_neg(C*scale*w["eps"])
    # .75 < |v|, still inside the small-field chart. Below the transition
    # there is a gap even at the competing well.
    cold_side = 4*exp_neg(point(".5625")*w["eps"]*scale)
    hot_side = (tail(point("1.72"),point(".05"))+
                tail(point("3.43"),w["em"])+tail(4*ONE,w["ep"]))
    far = tail(w["far"],ONE)
    leak = 2*exp_neg(32*ONE)*w["total"]
    floor = point(".4")*point("-.28").exp()-leak
    demand(floor.lo>0,"normalization")
    def probability(x):
        return I(((w["gt"]*(x+far)+leak)/floor).hi)
    return dict(below=probability(cold_center+cold_side),above=probability(hot_center+hot_side))


def solve(v,tol):
    w = setup(v,tol)
    def passes(j):
        z = error(w,j*GRID)
        return z is not None and max(u.hi for u in z.values())<=S//4
    l,h = 0,10**19//GRID
    demand(passes(h),"sufficient N")
    while h-l>1:
        j = (h+l)//2
        if passes(j):
            h = j
        else:
            l = j
    n = h*GRID
    return dict(N=n,settings=pair(w),single_miss=pair(error(w,n)))


def sampling():
    bad = sum(comb(HITS,i)*3**(HITS-i) for i in range((HITS+1)//2,HITS+1))
    err = bad*ONE/4**HITS
    union = 24*err
    demand(union.hi<point(".00001").lo,"simultaneous success")
    return dict(per_side=HITS,estimates=12,median_error=fmt(err.hi),any_error=fmt(union.hi))


def slice_box(row,band,far):
    z = row["values"]
    cut = box(z["cut"])
    x,p,g = [box(z[k]) for k in ("x","P","g")]
    demand(row["delta"]==band["delta"] and not (cut-point(band["cut"])).sign(),"cut")
    demand(far["delta"]==row["delta"] and box(far["far"]).lo>=box(z["kappa"]).hi,"band gap")
    rt = I(max(box(band[k]).mag() for k in ("Rt","grad")))
    return dict(t=point(".125"),g=g,x=x,p=p,cut=cut,c=box(band["b"]),rt=rt,cap=point(".000001"),
                gap=box(z["kappa"]),tail_t=ZERO)


def run(folder):
    paths = [folder/k for k in ("series9.json","slice_refined.json","slice_band.json","slice_far.json")]
    data,slice_data,band_data,far_data = map(verified,paths)
    demand(all(a["passed"] for a in (data,slice_data,band_data,far_data)) and far_data["T"]==band_data["T"] and data["order"]==9
           and len(slice_data["cases"])==2 and box(band_data["T"]).lo<=point(".124999").lo
           and box(band_data["T"]).hi>=point(".125001").hi,"inputs")
    cases = []
    def add(label,tag,v):
        opts = {s:solve(v,point(s)) for s in TARGETS}
        cases.append(dict(delta=label,tag=tag,bounds=pair(v),targets=opts))
        print(label,tag,[(k,u["N"],float(u["settings"]["half_width"][0]),
                          float(u["settings"]["T_half_width"][0])) for k,u in opts.items()])
    for row,z in zip(data["rows"],data["cases"],strict=True):
        c = Long(row)
        for tag in ("P","Q"):
            add(c.label,tag,station(c,z[tag]))
    for row,band,far in zip(slice_data["cases"],band_data["cases"],far_data["cases"],strict=True):
        add(row["delta"],"fixed_T",slice_box(row,band,far))
    return dict(**provenance(SOURCES,paths),passed=True,cases=cases,grid=GRID,
                sampling=sampling(),buffer=fmt(BUFFER.lo),calibration=fmt(GAIN.hi))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.input.resolve())
    print(result["sampling"])
    write(args.output,result)
