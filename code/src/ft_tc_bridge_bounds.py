"""Outward analytic interpolation budgets for the FT-TC bridge.

See manuscript/theory/finite-t-bridge-analytic.md. These are errors for
interpolating exact node values. The field Taylor tail, node arithmetic,
coefficient transform and interval evaluation must be enclosed separately.
"""
import argparse
from fractions import Fraction as Rat
import hashlib
import json
from pathlib import Path
import subprocess

from ft_tc_enclosure import ONE, ZERO, S, scaled
from ft_tc_upper_bounds import ROOT, enclose, need, show, square, tail


BOUNDS = (".137", ".19", ".39", ".40026")
GRID = (64, 32)
RADII = ("4.5", "64")
Q, C = "2", "1"
X_END, OUTER, INNER = "1.6", "1.65", ".04"
F_MAX = (10**6, 10**5)
FIELD_MAX = (2*10**22, 2*10**18)
BUDGET = {"F": "1e-30", "F_beta": "1e-28", "F_delta": "1e-25",
          "F_beta_beta": "1e-25", "field": "1e-16"}


def spectral_bounds(beta, delta, r, axis, eta=".02"):
    """Isolate the zero-field branch by a circle around its dominant path."""
    need(axis in ("beta", "delta") and r > 1, "ellipse")
    b0, b1 = map(enclose, beta)
    d0, d1 = map(enclose, delta)
    semiaxis = enclose((r+1/r)/2)
    bi = ZERO
    if axis == "beta":
        mid, width = (b0+b1)/2, (b1-b0)/2
        b0, b1 = mid-width*semiaxis, mid+width*semiaxis
        bi = width*enclose((r-1/r)/2)
    else:
        mid, width = (d0+d1)/2, (d1-d0)/2
        d0, d1 = mid-width*semiaxis, mid+width*semiaxis
    need(min(b0.lo, d0.lo) > 0 and d1.hi < scaled(".8"), "real domain")
    c0 = enclose(".8")+d0
    v, w = (-b0*d0).exp(), (-b0*c0/2).exp()
    e = enclose(eta)
    lam = ONE-e
    margin = e*(lam-v)-square(w)
    need(e.lo > 0 and margin.lo > 0, "Rouche isolation")
    b = w/(lam-v)
    gap = 1-(v+e)/lam
    need(gap.lo > 0 and b.hi < S, "spectral projection")
    a_norm = (1+2*square(w)+square(v)).sqrt()/lam
    # |beta|^2/Re(beta) <= beta_max + beta_im^2/beta_min.
    diagonal = (b1+square(bi)/b0)/c0
    z = (diagonal+square(b1)*(2*b*w+square(b*v)))/(4*square(lam)*(1-square(b)))
    return dict(beta_min=b0, beta_max=b1, beta_im=bi, delta_min=d0, delta_max=d1,
                v=v, w=w, eta=e, margin_min=margin, lambda_min=lam, b=b,
                gap_min=gap, A=a_norm, z=z, a=z/b0)


def circle(u, R):
    """Majorants on a circle in the complex x=h^2 plane."""
    q, theta = enclose(Q), enclose(C)*R
    lam = u["lambda_min"]
    arg = u["beta_max"]*R.sqrt()/2
    mass = (arg.exp()+(-arg).exp())/2-1
    b2, d = 4*mass/square(lam), 2*mass/lam
    ell = (u["z"]*R).exp()
    W = 2*q*ell+square(q)*R+square(d)/R
    c = square(ell+theta)*(ell+u["A"])+(ell+2*theta)*b2+d*b2
    g = W*c+2*q*b2*square(d+theta)
    return dict(R=R, mass=mass, B2=b2, d=d, L=ell, W=W, shift=ell+theta,
                C=c, G=g, trace=2*g)


def axis_check(axis, beta, delta, radius, f_max, field_max):
    r = Rat(radius)
    u = spectral_bounds(beta, delta, r, axis)
    x, R = map(enclose, (X_END, OUTER))
    need(0 < x.lo and x.hi < R.lo, "field radius")
    small = circle(u, enclose(INNER))
    small["F"] = square(small["G"])/(square(2*enclose(Q)*small["R"])
                                     *u["gap_min"]*u["beta_min"])
    need(small["F"].hi < f_max*S, "quartic bound")
    large = circle(u, R)
    large["H"] = square(large["G"])/(square(R)*(R-x))
    lam = u["lambda_min"]
    large["ring"] = ((3*u["z"]*x).exp()
                     + 8*(3*u["beta_max"]*x.sqrt()/2).exp()/(lam*square(lam)))
    need(max(u["a"].hi, *(large[k].hi for k in ("W", "shift", "trace", "H", "ring")))
         < field_max*S, "field bound")
    return dict(radius=radius, limits=show(u), small=show(small), field=show(large))


def panel():
    t0, t1, d0, d1 = map(Rat, BOUNDS)
    need(0 < t0 < t1 and d0 < d1, "physical domain")
    b0, b1 = 1/t1, 1/t0
    axes = {name: axis_check(name, (b0, b1), (d0, d1), RADII[i], F_MAX[i], FIELD_MAX[i])
            for i, name in enumerate(("beta", "delta"))}
    nb, nd = GRID
    rb, rd = map(Rat, RADII)
    gb, gd = 2/(b1-b0), 2/(d1-d0)
    eb, ed = tail(nb, rb, F_MAX[0]), tail(nd, rd, F_MAX[1])
    # Differentiate the outer interpolant, so the other axis needs no derivative.
    errors = dict(F=ed+2*nd*eb,
                  F_beta=gb*(tail(nb, rb, F_MAX[0], 1)+2*nb**3*ed),
                  F_delta=gd*(tail(nd, rd, F_MAX[1], 1)+2*nd**3*eb),
                  F_beta_beta=gb**2*(tail(nb, rb, F_MAX[0], 2)+2*nb**5*ed),
                  field=tail(nd, rd, FIELD_MAX[1])+2*nd*tail(nb, rb, FIELD_MAX[0]))
    for k, value in errors.items():
        need(0 < value < Rat(BUDGET[k]), k+" budget")
    return dict(bounds=list(BOUNDS), grid=list(GRID), q=Q, c=C,
                RF=list(F_MAX), field_bounds=list(FIELD_MAX), x_R=[X_END, OUTER],
                axis=axes, error_upper=show({k: enclose(v) for k, v in errors.items()}),
                budget=BUDGET.copy())


def evaluate():
    files = [Path(__file__).with_name("ft_tc_"+s+".py").resolve()
             for s in ("bridge_bounds", "upper_bounds", "enclosure")]
    return dict(seed=None, J="-0.2", omega="1",
                base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                             text=True).strip(),
                hashes={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in files}, **panel())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", required=True, type=Path)
    target = ap.parse_args().output
    data = evaluate()
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(data, output, indent=2, allow_nan=False)
        output.write("\n")
    print(data["error_upper"])
