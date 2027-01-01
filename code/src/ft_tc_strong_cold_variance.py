"""Necessary size for simultaneous mean heat and photon accuracy.

Confine the path-source displacement using an all-field six-site trace
and a quantum quadrature tail. This step makes no phase-mixture ansatz.
"""
import argparse
from functools import lru_cache
from math import factorial
from pathlib import Path

from ft_tc_deep_bound import spin_zero
from ft_tc_deep_trace import graph, advance, DEN
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, provenance
from ft_tc_scale_series import mid
from ft_tc_strong_size_kernel import hi, lo, decay
from ft_tc_upper_join import verified

CODE = ("strong_cold_variance","deep_bound","deep_trace","enclosure","global_report",
        "open_trace","scale_field","scale_series","strong_size_kernel","upper_join")
ORDER, DEPTH = 45, 280
LIMIT = point(".95")
XMAX = 2


@lru_cache(None)
def moments(label):
    """Exact rational six-site traces of (-H)^p, stored on a 60-digit grid."""
    weight = {"0.3985":7970, "0.3995":7990}[label]
    rows,diag = graph(6, ORDER-1, weight)
    demand(DEN == 40000 and max(abs(r[0]) for r in rows) <= 12*DEN//5, "row norm")
    demand(9*(12+15) < 5*49 and DEPTH+1 > 98 and
           128*(DEPTH+1)*49**(DEPTH+1)*S < factorial(DEPTH+1), "series tail")
    vec = [0]*(len(rows)+1)
    for i,_ in diag:
        vec[i] = 1
    series = []
    den = 1
    for p in range(DEPTH+1):
        if p:
            vec = advance(vec,rows)
            den *= DEN
        terms = [sum(vec[i+j]*m for i,m in diag)*S for j in range(ORDER)]
        series.append([I(v//den,-(-v//den)) for v in terms])
    return series


def coefficients(label, temperatures):
    """Upper bound for [y^j] Z_6 / lambda_0^6 with y=beta*h^2."""
    d = point(label)
    interval = 1/temperatures
    b = mid(interval)
    db = I((interval-b).mag())
    demand(6*S <= interval.lo <= interval.hi <= 9*S, "beta range")
    a,c = [(b*(point(".2")+s*d/2)).exp() for s in (1,-1)]
    disc = ((a-c)*(a-c)+4*(-2*b/5).exp()).sqrt()
    lam = (a+c+disc)/2
    rho = (a+c-disc)/(2*lam)
    energy = spin_zero(1/b,d)[0]
    result = []
    for j,row in enumerate(zip(*moments(label))):
        total = row[-1]
        deriv = DEPTH*row[-1]
        for k in range(DEPTH,0,-1):
            total = row[k-1]+b*total/k
            deriv = (k-1)*row[k-1]+b*deriv/k
        norm = power(lam,6)*power(b,j)
        w = (total+I(-1,1))/norm
        if j == 0:
            demand(not (w-1-power(rho,6)).sign(), "classical trace")
            continue
        dw = ((deriv+I(-1,1))/norm+(6*b*energy-j)*w)/b
        # Each positive path weight has concave log as a function of beta.
        h = db*(point("4.8")+ONE*j/6)
        err = h*h*h.exp()/2
        result.append(hi(w*(1+err)+I(dw.mag())*db))
    y = hi(interval)
    # Remainder on y in [0,2 beta].  lambda_0 >= exp(beta*(.2+d/2)).
    ratio = 9*y*y*XMAX/((2*ORDER+1)*(2*ORDER+2))
    demand(ratio.hi<S, "field tail")
    result.append(hi(64*power(9*y,ORDER)/factorial(2*ORDER)/(1-ratio)))
    return result


def margin(coeff, m, cut, beta):
    """Lower polynomial after cancelling y=0. Fold negative high coefficients."""
    rate = 6*m
    term, powers = ONE, []
    for j, w in enumerate(coeff, 1):
        term = term*rate/j
        powers.append(term-w)
    for j in range(len(powers)-1, 1, -1):
        if powers[j].lo < 0:
            powers[j-1] += I(powers[j].lo)*hi(beta)*XMAX
            powers[j] = ZERO
    y = lo(beta*cut)
    val, slope = ZERO, ZERO
    for w in reversed(powers):
        slope = y*slope+val
        val = y*val+w
    return val, slope


def barrier(coeff, M, cut, beta):
    """Find a positive pressure margin at all h^2>=cut, including h^2>2."""
    if min(s.lo for s in margin(coeff, M, cut, beta)) <= 0:
        return None
    left, right = ZERO, hi(cut*cut/60)
    for _ in range(10):
        k = mid(I(left.lo, right.hi))
        if min(s.lo for s in margin(coeff, M-k, cut, beta)) > 0:
            left = k
        else:
            right = k
    if left.lo == 0:
        return None
    value, slope = margin(coeff, M-left, cut, beta)
    demand((M-left).lo>0 and (16*XMAX*power(M-left, 2)).lo>S and
           min(value.lo, slope.lo)>0, "pressure margin")
    return left, value, slope


def improvement(start, g, M, T, cut, kappa, target, limit):
    """New integer exclusion given N >= start and pressure margin kappa."""
    demand(start >= 100000 and T.inv().hi<=9*S and T.inv().lo>=6*S, "thermal strip")
    # Coarse ring contraction. The same cap holds on the entire size range.
    demand(point("3.6").exp().hi<100*S and 2*99**100<100**100 and
           100*10**20 < 2**999, "ring prefactor")
    b = 1/lo(T)
    G = hi((1+point("1e-20"))*lo(T)*((b/2).exp()-(-b/2).exp()))
    radius = hi((30*ONE/(4*start*lo(T))).sqrt())
    bound = hi(power((hi(M)*cut).sqrt()+radius, 2))
    g2 = hi(g*g)
    penalty = start*kappa*cut/hi(T)
    bad = hi(2*G*((hi(M)/kappa).sqrt()*decay(penalty)+2*decay(30*ONE)))
    if bad.hi>S or bound.hi>=g2.lo:
        return None
    nb = hi(1/((1/hi(T)).exp()-1))
    D = hi((ONE/2+nb-lo(T))/2)
    quadratic = bound*bound/4+g2*g2*bad
    linear = bound*(1+2*nb)/2+(bound+g2)*D
    constant = nb*(1+nb)+power(1+2*nb, 2)/4
    # N Var(n/N) <= N*quadratic + linear + constant/start.
    def test(n):
        return hi(limit*(n*quadratic+linear+constant/start))
    edge = (target/limit-linear-constant/start)/quadratic
    end = -(-edge.lo//S)
    if end <= start:
        return None
    demand(test(end-1).hi<target.lo, "integer exclusion")
    return dict(first=start,last=end-1,blur=fmt(radius.hi),displacement2=fmt(bound.hi),
                action=fmt(penalty.lo),probability=fmt(bad.hi),check=fmt(test(end-1).hi),
                variance=[fmt(z.hi) for z in (quadratic,linear,constant)])


def station(label,z,therm,first):
    t,g,p = [box(z[k]) for k in ("T","g","P")]
    tau = point(therm["tau"])
    T = I((t-tau).lo,(t+tau).hi)
    coeff = coefficients(label,T)
    M = 1/(16*g*g)
    limit = point(therm["J_per_site_max"])
    target = lo(power(LIMIT*p,2))
    start = first["min_N"]
    demand(target.lo==point(first["target"]).lo and limit.lo>0 and
           first["min_N"]>=100000 and min(c.lo for c in coeff)>0, "anchor")
    panels = []
    cuts = (*range(3000,999,-200),*range(900,299,-50),*range(290,149,-10),*range(148,27,-2))
    for num in cuts:
        cut = ONE*num/10000
        gap = barrier(coeff,lo(M),cut,T.inv())
        if gap is None:
            continue
        kappa,val,slope = gap
        steps = []
        for _ in range(4):
            step = improvement(start,g,M,T,cut,kappa,target,limit)
            if step is None:
                break
            steps.append(step)
            start = step["last"]+1
        if steps:
            panels.append(dict(x=fmt(cut.lo),kappa=fmt(kappa.lo),margin=fmt(val.lo),
                               derivative=fmt(slope.lo),exclusions=steps))
    demand(start>first["min_N"] and start<therm["mean_N"], "ordering")
    return dict(T=T.pair(),tau=therm["tau"],target=fmt(target.lo),J_per_site_max=fmt(limit.hi),
                original=first["min_N"],min_N=start,mean_N=therm["mean_N"],
                gain=(start*ONE/first["min_N"]).pair(),panels=panels,
                coefficients=[fmt(x.hi) for x in coeff])


def run(folder):
    paths = [folder/(name+".json") for name in
             ("thermometry","peaks9","discrimination","size_mean","join9")]
    therm,peaks,prior,means,joined = rows = list(map(verified,paths))
    demand(all(r["passed"] for r in rows) and peaks["order"]==joined["order"]==9
           and means["target"]=="0.05", "input records")
    cases = []
    for a,b,c in zip(therm["cases"],peaks["cases"],prior["cases"],strict=True):
        label = a["delta"]
        demand(label==b["delta"]==c["delta"], "field")
        rec = {}
        for tag,z in b["stations"].items():
            rec[tag] = station(label,z,a["stations"][tag],c["stations"][tag]["necessary_means"])
            print(label,tag,rec[tag]["original"],rec[tag]["min_N"],flush=True)
        cases.append(dict(delta=label,stations=rec))
    return dict(**provenance(CODE,paths),passed=True,cases=cases,ring=6,depth=DEPTH,order=ORDER,
                scope="Necessary N for simultaneous accurate exact means only, no sampling guarantee.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    write(args.output,run(args.input.resolve()))
