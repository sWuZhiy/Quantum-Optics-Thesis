"""Resource laws near two positive-temperature folds, no cavity cutoff."""
import argparse
from pathlib import Path

from ft_tc_crossing_roots_gauge import PI
from ft_tc_crossing_roots import (
    HERE, I, ZERO, alpha, box, demand, provenance, pt, verified, write,
)


def exponential(p):
    y = (p/16).exp()
    for _ in range(4):
        y *= y
    return y


def integral(a, end, n, order=96):
    """Integral exp(-z^4 + a z^2) from 0 to end. Cauchy circle at 2 half-cells."""
    demand(n > 0 and order >= 4 and end.lo > 0, "cell parameters")
    r = end / (2*n)
    total = ZERO
    for i in range(n):
        z = (2*i + 1)*r
        rr, zz = r*r, z*z
        p = (zz*(a-zz), 2*z*r*(a-2*zz), rr*(a-6*zz), -4*z*r*rr, -rr*rr)
        majorant = exponential(p[0] + I(sum(2**k*p[k].mag() for k in range(1,5))))
        error = (majorant / 2**order).hi
        q = [exponential(p[0])]
        value = q[0]
        for j in range(1, order+1):
            q.append(sum(k*p[k]*q[j-k] for k in range(1, min(j,4)+1)) / j)
            if j % 2 == 0:
                value += q[j] / (j+1)
        total += value + I(-error, error)
    return total * 2*r


def half(a):
    """The tail after z=3 is bounded by the tangent of the exponent."""
    demand(a.hi <= pt("5").hi, "tangent tail")
    tail = (exponential(9*a-81) / (108-6*a)).hi
    return integral(a, pt("3"), 48) + I(0,tail)


def optimum(a, t, eps):
    """One common optical decision rule for s=0 and s=+-sqrt(2)."""
    demand(a.lo > 0 and t.lo > eps.hi > 0 and (t+eps).hi < pt("1").lo, "trial")
    p, q = half(a), half(-a)

    def evaluate(y):
        u, v = p-integral(a,y,14), integral(-a,y,14)
        demand(u.lo > 0 and v.lo > 0, "positive mass")
        return u/p*(v/q)*(v/q), 2*u-(2*a*y*y).exp()*v

    lower, _ = evaluate(t)
    l, h = (evaluate(y)[1] for y in (t-eps,t+eps))
    demand(l.lo > 0 and h.hi < 0, "strict optimum bracket")
    gain = eps * I(max(l.hi,-h.lo)) / (p*q)
    upper = I(lower.lo, (lower+gain).hi)
    record = dict(a=a, t=t, radius=eps, positive_half=p, negative_half=q,
                  slope_left=l, slope_right=h, trial=lower, gain_cap=gain, optimum=upper)
    return upper, {k:v.pair() for k,v in record.items()}


def continuous(row, laws):
    t = box(row["T"])
    c = -box(row["alpha_TT"])
    theta = c / (8*(t*box(laws["second"]["a4"])).sqrt())
    demand(theta.lo > 0, "quartic coefficient")
    left, right = pt("4.381192206739"), pt("4.381192206741")
    guards = []
    for a, sign in ((left,-1),(right,1)):
        p, rec = optimum(a, pt(".82032116890172"), pt(".00000000001"))
        demand((p-pt(".95")).sign() == sign, "optimum classification")
        guards.append(rec)
    critical = I(left.lo, right.hi)
    c4 = (critical/theta)*(critical/theta)
    return dict(theta=theta.pair(), critical=critical.pair(), NW4=c4.pair(),
                trials=guards)


def prob_single(c, a, r):
    y = (c*a).exp()
    return y*r/(1+y*r) * (y/(r+y)) * (y/(r+y))


def symmetric(z):
    """P[|standard normal|<z], Taylor series with decreasing tail from j=64."""
    demand(0 < z.lo and z.hi <= pt("3").hi, "error function range")
    x = z/pt("2").sqrt()
    t, val = x, x
    for j in range(1,65):
        t *= -x*x/j
        val += t/(2*j+1)
    return 2*(val+I(-(t/129).mag(),0)) / PI.sqrt()


def heat(q, v):
    return (symmetric(pt(".048")*q*pt(str(v)).sqrt())
            + symmetric(pt(".052")*q*pt(str(v)).sqrt())) / 2


def resources(t,d,lam,rate,ql):
    # Maximum and minimum at the chosen optical scale endpoints.
    y = (200*I(rate.hi)).exp()
    opt = ((1+8*y*y).sqrt()-1)/(4*y)
    upper = prob_single(200,I(rate.hi),opt)
    lower = min(prob_single(233,I(rate.lo),I(z)).lo for z in (lam.lo,lam.hi))
    demand(upper.hi < pt(".95").lo < lower, "optical crossing")

    # Static zero-field log(lambda)'' with respect to beta.
    j, b = pt("-.2"), d/2
    c = ((b/t).exp()+(-b/t).exp())/2
    s = ((b/t).exp()-(-b/t).exp())/2
    e = (4*j/t).exp()
    r = (s*s+e).sqrt()
    v = b*s*c+2*j*e
    r2 = (b*b*(s*s+c*c)+8*j*j*e)/r-v*v/(r*r*r)
    u = (b*s+v/r)/(c+r)
    v0 = (b*b*c+r2)/(c+r)-u*u
    v1 = v0-8*rate*t*t*t*t
    demand(v0.lo > v1.hi and v1.lo > 0, "limiting variances")

    # m pooled energies. Each preparation separately supplies one q.
    q = ql/(v0+v1).sqrt()
    small, large = 9224000,9292000
    pl, ph = heat(I(q.hi),small), heat(I(q.lo),large)
    eps = pt(".001")
    charge = large*4*rate*eps*(1-eps)/20
    demand(charge.lo > pt("36").hi and lam.hi < pt("3").hi
           and (1/lam).hi < pt("3").hi, "wrong-well rates")
    miss = 84*3*exponential(pt("-36"))
    demand(pl.lo > pt(".5").hi and (pl*pl).hi < pt(".95").lo < (ph*ph-miss).lo,
           "joint scaling bracket")
    return dict(optical_NW2=[200,233], optical_below_upper=upper.pair(),
                optical_above_lower=I(lower).pair(), variance0=v0.pair(), variance1=v1.pair(),
                energy_repeats_inclusive=[1,20], halfwidth_over_W=eps.pair(),
                energy_mNW2=[small,large], energy_below_upper=(pl*pl).pair(),
                energy_above_lower=(ph*ph-miss).pair(), total_miss_cap=miss.pair())


def coexistence(fold):
    row = fold["folds"][1]
    g,t,d,x,h,w,q = [box(row[key]) for key in (
        "g","T","delta","x","eta","width_over_sqrt","abs_Q_over_sqrt")]
    fxx = [box(u["Fxx"]) for u in fold["convexity"]["Hessian"]]
    a0 = 2*(1/(16*g*g)-alpha(t,d).v)
    a1 = -4*t*x*x*I(min(y.lo for y in fxx),max(y.hi for y in fxx))/h
    free = t*((1/(2*t)).exp()-(-1/(2*t)).exp())
    lam0 = 2*(a0/a1).sqrt()
    lam = lam0 * I((1/free).lo, free.hi)
    rate = q/(4*t*t*w)
    demand(h.hi < 0 and min(rate.lo,lam.lo,a0.lo,a1.lo) > 0, "two nondegenerate wells")
    bounds = resources(t,d,lam,rate,q/w)
    return bounds | {k:v.pair() for k,v in dict(normal_curvature=a0, ordered_curvature=a1,
                static_odds=lam0, quantum_odds=lam, rate=rate, latent_rate=q/w).items()}


def run():
    paths = [HERE/name for name in ("fold.json","continuous.json","laws.json")]
    f, c, l = map(verified,paths)
    demand(all(doc["passed"] for doc in (f,c,l)), "prior checks")
    code = ("crossing_roots_resources","crossing_roots","crossing_roots_gauge","scaleup_field_fold",
            "enclosure","scale_field","upper_join","global_report","open_trace")
    return dict(**provenance(code, paths), passed=True,
                first=coexistence(f), second=continuous(c["folds"][1],l),
                scope="Leading size constants as W tends to zero, not finite-W bounds.",
                optical_temperatures="Tmid, Tmid+-W/sqrt(2)", confidence="0.95",
                measurement="independent q at three temperatures; energy and q in a separate experiment")


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    demand(not args.output.exists(), "output exists")
    write(args.output, run())
