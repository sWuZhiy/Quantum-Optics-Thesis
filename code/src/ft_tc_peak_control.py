"""Exact equilibrium control: tune the sign and exponent of the peak separation."""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_enclosure import I, ONE, ZERO, S


ROOT = Path(__file__).resolve().parents[2]


def log_two(n=70):
    """2 atanh(1/3), with positive remainder bounded by a geometric tail."""
    value = sum(Fraction(2, (2*i+1)*3**(2*i+1)) for i in range(n))
    top = value + Fraction(18, 8*(2*n+1)*3**(2*n+1))
    return I(int(S*value), int(S*top)+1)


def require(test):
    if not test:
        raise ArithmeticError("control-model check failed")


def amplitudes():
    """All derivatives are evaluated at T=1, epsilon=0, per site."""
    l = log_two()
    weight0 = 1/l - 6*ONE/5
    require(0 < weight0.lo <= weight0.hi < S)
    m, a = ONE/2, l-ONE/2
    s = a/m
    k, v = ONE/20, ONE/360
    gamma = a / (2*(2*ONE).sqrt())
    rows = {}
    for label, weight in (("k2", ONE), ("k3", ZERO), ("tuned", weight0)):
        r = 9-5*weight
        b = (30-6*r/5)*l*l/48
        st = (6-2*r/5)*l*l-2*l
        require(min(b.lo, gamma.lo, s.lo) > 0)
        record = dict(fraction_k2=weight, B=b, S_T=st, width_sqrt=2*gamma*(k/b).sqrt(),
                      separation_linear=gamma*k*st/(2*b*s))
        if label == "tuned":
            # S_T vanishes exactly by substitution. Keep the moving peak term.
            vt = (28*l-10)/720
            fte = (1-l)/5
            xe = k/(2*v)
            xte = -(fte+2*vt*xe)/(2*v)
            tphi = (xte+s*xe)*v/b
            m1, m2, m3 = 2*l, (10-2*r/5)*l*l, (32-12*r/5)*l*l*l
            ptt = 2*(3*r/5-3)*l*l/5
            mtt = (m2-4*m1+2)/2
            mttt = (m3-9*m2+18*m1-6)/2
            me, mte = -ONE/5, -(m1-2)/5
            mtte = -(ptt+2*(m2-6*m1+6)/5)/2 - b*k/v
            stt = 2*(mtt/m-s*s)+mttt/m-3*s*mtt/m+2*s*s*s
            ste = (1-2*s)*(mte/m-s*me/m)+mtte/m-mtt*me/(m*m)
            c2 = gamma*k*(ste+stt*tphi)/(2*b*s)
            record.update(T_phi_linear=tphi, S_TT=stt, S_Tepsilon=ste,
                          separation_quadratic=c2,
                          cancellation_fraction_linear=-c2*b*s/(gamma*k*l*l))
            require(st.sign() == 0 and c2.hi < 0)
        else:
            require(st.sign() == (1 if label == "k2" else -1))
        rows[label] = {key: z.pair() for key, z in record.items()}
    return rows


def levels(k, epsilon):
    """Degeneracy, energy, signed cavity moment; omega = k_B = 1."""
    if k not in (2, 3):
        raise ValueError("unknown species")
    l, u = D(2).ln(), D(5).sqrt()
    return ((8 >> k, -k*l-epsilon, D(0)), (8 << k, k*l-epsilon, D(0)),
            (5, -l, D(-1)), (5, -l, D(1)), (64, 5*l, -u), (64, 5*l, u))


def moments(spectrum, t, q):
    weights = [(n*(q*m-e/t).exp(), e, m) for n, e, m in spectrum]
    z = sum(w for w, _, _ in weights)
    a = sum(w*m for w, _, m in weights)/z
    e = sum(w*r for w, r, _ in weights)/z
    return (z.ln(), a, sum(w*m*m for w, _, m in weights)/z-a*a,
            e, sum(w*r*r for w, r, _ in weights)/z-e*e,
            sum(w*r*m for w, r, m in weights)/z-e*a)


def slopes(t, eps, species):
    """Evaluate the full single-site trace at q=h/T. Numerical diagnostic only."""
    base = [(w, z, moments(z, t, D(0))) for w, z in species]
    q = 3*eps.sqrt()
    for _ in range(16):
        ell = a = var = de = dv = cov = D(0)
        for w, z, z0 in base:
            y = moments(z, t, q)
            ell += w*(y[0]-z0[0])
            a += w*y[1]
            var += w*y[2]
            de += w*(y[3]-z0[3])
            dv += w*(y[4]-z0[4])
            cov += w*y[5]
        jac = q*var-a
        require(q > 0 and jac < 0 and ell > 0)
        step = (q*a-2*ell)/jac
        if abs(step) < D("1e-40"):
            break
        q -= step
    else:
        raise ArithmeticError("unresolved field maximum")
    dq = -(q*cov-2*de)/(jac*t*t)
    dp = ell+t*(de/(t*t)+a*dq)
    heat = de-t*ell
    require(heat > 0)
    return dp, dv/(t*t)+cov*dq-dp, (t*q*q/ell).sqrt()/4


def pair(label, eps, digits=80):
    with localcontext() as ctx:
        ctx.prec = digits
        p = {"k2": D(1), "k3": D(0), "tuned": 1/D(2).ln()-D("1.2")}[label]
        species = [(w, levels(k, eps)) for k, w in ((2, p), (3, 1-p)) if w]
        lo, hi = 1-2*eps, 1+2*eps
        left, right = slopes(lo, eps, species), slopes(hi, eps, species)
        out = {}
        for j, name in enumerate(("phi", "Q")):
            x, y = lo, hi
            a, b = left[j], right[j]
            require(a > 0 > b)
            for _ in range(14):
                t = y-b*(y-x)/(b-a)
                require(lo < t < hi)
                u = slopes(t, eps, species)
                if abs(u[j]) < D("1e-33"):
                    break
                x, y, a, b = y, t, b, u[j]
            else:
                raise ArithmeticError("unresolved peak")
            out["T_"+name], out["g_"+name] = t, u[2]
        power = 2 if label == "tuned" else 1
        out["scaled"] = (out["g_phi"]-out["g_Q"])/(eps**power)
        return {k: str(z) for k, z in out.items()}


def run():
    analytic = amplitudes()
    probes = {}
    for name, row in analytic.items():
        probes[name] = {e: pair(name, D(e)) for e in ("1e-4", "1e-6", "1e-8")}
        asymptote = D(row.get("separation_quadratic", row["separation_linear"])[0])
        errors = [abs(D(v["scaled"])/asymptote-1) for v in probes[name].values()]
        require(errors[0] > errors[1] > errors[2] and errors[2] < D("1e-4"))
        check = D(pair(name, D("1e-8"), 72)["scaled"])
        require(abs(check-D(probes[name]["1e-8"]["scaled"])) < D("1e-15"))
    src = Path(__file__).resolve()
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                text=True).strip(), seed=None, python=platform.python_version(),
                model="commuting onsite levels; see finite-t-peak-control.md",
                omega="1", J="0", species=[2, 3], nominal_temperature="1",
                hashes={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (src, src.with_name("ft_tc_enclosure.py"))},
                convention="g_phi minus g_Q; divide by epsilon (tuned: epsilon squared)",
                enclosures=analytic, passed=True,
                diagnostic="Full trace secant roots; 80 digits, final scaled offset rechecked "
                           "at 72. No interval bound or finite-epsilon uniqueness claim.",
                probes=probes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    path = parser.parse_args().output
    data = run()
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(data, out, indent=2)
        out.write("\n")
