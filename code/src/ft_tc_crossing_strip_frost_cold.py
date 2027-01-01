"""Cold topology and entropy sign for .4<=Delta<=.40026."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from ft_tc_crossing_strip_frost_energy import (BETA, D0, D1, C, X, PRICE, RATE,
                                              global_tasks, interval, exponential)
from ft_tc_crossing_strip_frost_grid import (K, DEPTH, N, B, CENTER, WIDTH, LABELS,
                                            MODULES, write, provenance)
from ft_tc_crossing_strip_frost_quartic import band, DOMAIN
from ft_tc_enclosure import I, S, ONE, ZERO, scaled, fmt
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_pair_trace import multiply
from ft_tc_scale_field import point, box, pm, power
from ft_tc_strong_chart import remainder
from ft_tc_upper_bounds import enclose, tail
from ft_tc_upper_join import verified

CODE = (*MODULES,"crossing_strip_frost_cold","crossing_strip_frost_energy",
        "crossing_strip_frost_quartic","crossing_strip_cold","crossing_strip_local",
        "strong_cold","strong_chart","low_peaks","pair_trace","upper_bounds")
H = point(".26")
HB = point(".065")
HD = point(".20")
LB = point("34")
A = point("1.2")
COLD = point(".01")


def contact(beta,a,h,j):
    """Trace for energy a(n1+n2)-j n1 n2 with both transverse fields h."""
    diag = [ZERO,a,a,2*a-j]
    eye = [[ONE if i==k else ZERO for k in range(4)] for i in range(4)]
    mat = [[beta*[-diag[i],h/2,h/2,ZERO][i^k]/256
            for k in range(4)] for i in range(4)]
    demand(max(sum(x.mag() for x in row) for row in mat)<=S//2 and
           2*S<(1<<45)*factorial(45),"contact series")
    y = eye
    for k in range(44,0,-1):
        z = multiply(mat,y)
        y = [[eye[i][j]+z[i][j]/k for j in range(4)] for i in range(4)]
    y = [[v+I(-1,1) for v in row] for row in y]
    for _ in range(8):
        y = multiply(y,y)
    return sum(y[i][i] for i in range(4))


def isolate(b,c,h,d):
    """Re beta>=b, |beta|<=c, |h_complex|<=h. Quantities here are real."""
    a = d+point(".8")
    demand(b.lo>0 and c.lo>=b.hi and a.lo>h.hi>0,"complex domain")
    ratio = c/b
    v = [contact(b,a,h*ratio,j*point(".8")) for j in range(3)]
    rr = ratio*(v[2]-2*v[1]+v[0]).sqrt()
    ray = ratio*(v[1]-v[0])
    eps = a-(a*a-h*h).sqrt()
    small = power(((-a*b+c*eps)/2).exp(),2)
    lower = (-c*eps/2).exp()*(1-small)
    disc = point(".2")
    margin = disc*(lower-disc-rr)-ray
    demand(margin.lo>0 and rr.lo>0 and ray.lo>0 and 2*lower.lo>S and
           small.hi<=scaled(".01") and (c*eps/2).hi<=scaled(".72") and
           (point(".52").exp()*point(".6")).lo>S and
           (point(".011").exp()*point(".99")).lo>S,"rank-one contour "+fmt(b.lo))
    # |log(lambda(h)/lambda(0))| <= .72+2*(.011+.52) < 2.
    return dict(b=fmt(b.lo),c=fmt(c.hi),h=fmt(h.lo),norm=fmt(rr.hi),
                contraction=fmt(ray.hi),free=fmt(lower.lo),margin=fmt(margin.lo))



def disks():
    """At beta>=34 use h=H*((34-.5)/(beta-.5))^2, at beta±.5 in the complex plane."""
    low,high = CENTER-5*WIDTH/4,CENTER+5*WIDTH/4
    ellipse = isolate(low,high,HB,point(".4"))
    radii = []
    for n in range(33,69):
        b,c = ONE*n/2,ONE*(n+1)/2
        real = isolate(b-ONE/2,c+ONE/2,H,point(".4"))
        delta = isolate(b,c,HD,point(".35"))
        radii.append(dict(real=real,delta=delta))
    last = isolate(LB-ONE/2,LB+ONE/2,H,point(".4"))
    return dict(ellipse=ellipse,radii=radii,halfline=last)


def coefficients(data):
    demand(data["N"]==N==64 and data["order"]==K==5 and data["degree"]==DEPTH
           and data["internal"]==B and data["center"]==CENTER.pair()
           and data["width"]==WIDTH.pair() and data["passed"] and
           [r["delta"] for r in data["rows"]]==list(LABELS),"node set")
    demand((CENTER-WIDTH).hi<=enclose(BETA).lo<LB.hi<=(CENTER+WIDTH).lo and
           DOMAIN.pair()==[fmt(interval(D0).lo),fmt(interval(D1).hi)],"box")
    step = point(".00015")
    u = (DOMAIN-point(".40015"))/step
    demand(DOMAIN.lo>=scaled(".4") and DOMAIN.hi<=scaled(".4003"),"three nodes")
    u = I(max(-S,u.lo),min(S,u.hi))
    records = []
    for k in range(3,6):
        y = []
        for row in data["rows"]:
            v = list(map(box,row["curves"][k-1]))
            demand(len(v)==N,"curve length")
            rem = sum(q.mag() for q in v[1:])
            y.append(v[0]+I(-rem,rem))
        left,mid,right = y
        raw = mid+(u/2)*(right-left+u*(left+right-2*mid))
        mag = F(2)/(F("14.25")*F(".065")**(2*k))
        beta_loss = 5*enclose(tail(N,F(2),mag,0))
        delta_loss = 2*point(".06")*power(step/point(".05"),3)/power(HD,2*k)
        # |u (u^2-1)| <= 1 and the sum of absolute cardinal coefficients <=5.
        price = raw+pm(beta_loss+delta_loss)
        records.append(dict(k=k,beta_loss=fmt(beta_loss.hi),delta_loss=fmt(delta_loss.hi),
                            coefficients=price.pair()))
    a,b,c = [box(r["coefficients"]) for r in records]
    x = I(0,interval(X).hi)
    loss = 2*point(".06")*remainder(5,x,2,H)
    val = 2*a+6*b*x+12*c*x*x-loss
    demand(val.lo>COLD.hi,"concavity before the final cold interval")
    return dict(factors=records,xx_loss=loss.pair(),minus_Rxx=fmt(val.lo))


def final_cold():
    # y=exp(-RATE*beta/2), comparison at 30y, optimizer cutoff at 10y.
    y = exponential(-RATE*34/2)
    sample,cut = 30*y,10*y
    r = H*H
    b0 = LB-ONE/2
    demand((b0*interval(RATE)).lo>32*S and (b0*point(".4")).lo>S and
           sample.hi<min(interval(X).lo,r.lo) and
           100*C>PRICE,"cold scales")
    loss = 2*sample/(LB*power(r,3)*(r-sample))
    sextic = interval(C)-interval(PRICE)/900-loss
    curvature = 2*remainder(3,cut,2,H)/LB
    # Bound (beta-.5)^16*y and (beta-.5)^4*y at beta=34.
    demand((2*sextic-curvature).lo>COLD.hi,"concavity on the half-line")
    return dict(disk="H*((34-.5)/(beta-.5))^2",b0=b0.pair(),y=y.pair(),sextic_loss=loss.pair(),sextic=fmt(sextic.lo),
                xx_loss=curvature.pair(),minus_Rxx=fmt((2*sextic-curvature).lo))


def latent(signs):
    # For F<0 the maximizing x is bounded by 28*beta*exp(-beta*A).
    demand(signs["F_beta"].lo>0 and signs["scaled"].lo>-28*COLD.lo,"thermal shifts")
    def price(b):
        z = exponential(-F("1.2")*b)
        beta = interval(b)
        size = 28*beta*z
        # Divide the thermal Cauchy tail by beta^2*z before taking bounds.
        r = H*H
        cost = 2*(1+2*beta)*28**2*z/(r*r*(r-size))
        demand(size.hi<min(interval(X).lo,r.lo) and cost.hi<signs["alpha_T"].lo,
               "positive entropy difference")
        return dict(beta=str(b),x=fmt(size.hi),loss=fmt(cost.hi),
                    margin=fmt((signs["alpha_T"]-cost).lo))
    demand((A*(LB-ONE/2)).lo>13*S,"decreasing losses")
    return [price(BETA),price(F(34))]


def run(folder):
    grid = folder/"fold"/"frost-grid.json"
    info = provenance(CODE,[grid])
    g = verified(grid)
    signs = band()
    geom = disks()
    boundary = global_tasks()
    middle = coefficients(g)
    cold = final_cold()
    entropy = latent(signs)
    # At d>=.4001, even the entire warm edge of this cold interval has F>0.
    right = band(box([".4001",".40026"]))
    low = right["F0"]-I(signs["scaled"].mag())*interval(BETA)*signs["z4"]
    demand(low.lo>0 and F("1.2")*BETA>1,"cold exclusion")
    demand(info["hashes"]==provenance(CODE,[grid])["hashes"],"source drift")
    return dict(**info,passed=True,delta=DOMAIN.pair(),T=["0",".06"],x=["0","infinity"],
                signs=pair(signs),disks=geom,boundary=boundary,middle=middle,
                halfline=cold,entropy=entropy,above_point4001_min_F=fmt(low.lo),
                scope="Onset x>0 exactly for F<0, then Q>0. At T=0 the unique maximizing x is 0.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
