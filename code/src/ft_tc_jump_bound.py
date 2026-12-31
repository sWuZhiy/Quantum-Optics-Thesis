"""Finite witnesses and lower bounds on the jump, J=-.2 and omega=1.

Use the continuous-imaginary-time spatial operator, not Trotter samples.
See manuscript/theory/finite-t-sign-enclosure.md for the analytic remainder.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import I, S, scaled, fmt
from ft_tc_sextic_box import sextic_box

ROOT = Path(__file__).resolve().parents[2]


def need(cond, message):
    if not cond:
        raise ArithmeticError(message)


def disk(temp, delta, method):
    """Isolate the leading eigenvalue on a circle of radius d."""
    beta = temp.inv()
    j = -S//5
    u, v = ((-beta*(I(j)+s*delta/2)).exp() for s in (-1, 1))
    w = (beta*I(j)).exp()
    disc = ((u-v)*(u-v)+4*w*w).sqrt()
    gap = 2*disc/(u+v+disc)
    need(gap.lo > 0 and gap.hi <= S, "check zero-field spectral gap")
    d = I(gap.lo//2)
    # Squared norm contribution of one constant and one two-flip path.
    # Sum over the two possible initial spins at the moving site.
    def mean(x, y):
        if x.lo == x.hi == y.lo == y.hi:
            return (-2*beta*x).exp()
        return ((-2*beta*x).exp()-(-2*beta*y).exp())/(2*beta*(y-x))

    mixed = -2*I(j)+delta/2
    h2 = mean(I(0),mixed)+mean(mixed,delta)
    need(method in ("block","full"), "unknown norm estimate")

    def test(i):
        r = I((temp*i/10000).lo)
        z = r*beta/2
        p, m = z.exp(), (-z).exp()
        if method == "full":
            margin = d-(p-m)
        else:
            # Jensen on the two possible initial spins bounds each
            # normalized 2x2 path block by one in spectral norm.
            nonconstant = (p+m-2)/2
            coupling2 = nonconstant+z*z*(h2-I(S//2))
            if coupling2.hi > nonconstant.hi:
                coupling2 = nonconstant
            margin = d*(1-d-nonconstant)-coupling2
        return r, margin

    low, high = 0, 20000
    while high-low > 1:
        mid = (low+high)//2
        if test(mid)[1].lo > 0:
            low = mid
        else:
            high = mid
    r, margin = test(low)
    need(r.lo > 0 and margin.lo > 0, "no isolated leading eigenvalue")
    # |log(1+z)| <= d + d^2 / (2(1-d)).
    bound = temp*(d+d*d/(2*(1-d)))
    return gap, r, d, margin, bound


def witness(t, d, method="block"):
    temp, delta = I(scaled(t)), I(scaled(d))
    need(temp.lo > 0 and delta.lo >= 0, "outside model")
    gap, r, circle, margin, bound = disk(temp, delta, method)
    coef = sextic_box(temp, delta)
    a, b, v = -coef["a2"], -coef["a4"], coef["a6"]
    need(min(a.lo,b.lo,v.lo) > 0, "need negative quartic and positive sextic")
    # R(h) - R(0) = b*x - v*x^2 + remainder, x = h^2.
    rr = r*r
    c = bound/((rr*rr)*(rr*rr))

    def tail(x):
        need(0 <= x.lo <= x.hi < rr.lo, "trial field outside disk")
        return c*x*x*x/(1-x/rr)

    def advantage(x):
        return b*x-v*x*x-tail(x)

    # Maximise the concave lower polynomial with its geometric remainder.
    # Bisection selects a trial point only. Its value is independently tested.
    l, u = 0, rr.lo//2
    for _ in range(88):
        m = (l+u)//2
        x = I(m)
        k = 1-x/rr
        slope = b-2*v*x-c*x*x*(2*k+1)/(k*k)
        if slope.lo > 0:
            l = m
        else:
            u = m
    x = I((l+u)//2)
    gain = I(advantage(x).lo)
    need(gain.lo > 0, "no strictly positive finite-field gain")
    # Exclude every 0 <= h^2 <= y via the monotone upper envelope.
    l, u = 0, x.lo

    def envelope(y):
        # Maximise the quadratic on [0,y]. Drop -v*x^2 if monotonicity
        # cannot be established over the entire interval.
        return b*y+tail(y)-(v*y*y if (b-2*v*y).lo >= 0 else I(0))

    for _ in range(80):
        m = (l+u)//2
        if envelope(I(m)).hi < gain.lo:
            l = m
        else:
            u = m
    y = I(l)
    upper = envelope(y)
    need(y.lo > 0 and upper.hi < gain.lo, "small fields not excluded")
    gc_upper = 1/(4*(a+gain).sqrt())
    depth = gain/(4*a.sqrt()*(a+gain).sqrt()*(a.sqrt()+(a+gain).sqrt()))
    jump = (y*(a+gain)).sqrt()
    need(min(depth.lo,jump.lo,(x*gain).lo) > 0, "insufficient enclosure scale")
    return dict(T=fmt(temp.lo), delta=fmt(delta.lo), gap=gap.pair(),
                coefficients={k:z.pair() for k,z in coef.items()},
                method=method, radius=fmt(r.lo), spectral_circle=fmt(circle.lo),
                isolation_margin=fmt(margin.lo), free_energy_bound=fmt(bound.hi),
                trial_squared=fmt(x.lo), trial_h=x.sqrt().pair(), tail_upper=fmt(tail(x).hi),
                gain_lower=fmt(gain.lo), excluded_squared=fmt(y.lo), excluded_gain_upper=fmt(upper.hi),
                local_energy_drop_lower=fmt((x*gain).lo), gc_upper=fmt(gc_upper.hi),
                depth_lower=fmt(depth.lo), jump_lower=fmt(jump.lo))


def report():
    coords = [(t, ".213") for t in (".247", ".253", ".255", ".256", ".257", ".2572", ".257474117")]
    coords += [(".12559936",d) for d in (".4001", ".4002", ".40024", ".40025851")]
    coords += [(".257",".2"), (".25726361",".2")]
    src = Path(__file__).resolve()
    paths = [src, src.with_name("ft_tc_enclosure.py"), src.with_name("ft_tc_sextic_box.py")]
    return dict(seed=None, J="-0.2", omega="1", scale=str(S),
                base=subprocess.check_output(["git","rev-parse","HEAD"], cwd=ROOT, text=True).strip(),
                source={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                rows=[witness(t,d) for t,d in coords], baseline=[witness(t,d,"full") for t,d in coords])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True, type=Path)
    out = ap.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    data = report()
    with out.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)
        stream.write("\n")
    for row in data["rows"]:
        print(row["T"], row["delta"], *[f"{float(row[k]):.6g}" for k in
              ("radius","gain_lower","depth_lower","jump_lower")])
