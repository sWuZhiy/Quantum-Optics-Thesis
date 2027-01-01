"""Independent local tests of heating paths, using only periodic-ring residues.

For fixed g, D(h)=r(T)h**2+a4(T)h**4+..., r=1/(16*g**2)+a2. The sign of r
detects local instability. Unless other minima have separately been excluded,
neither a positive r nor a crossing with a4>0 certifies the equilibrium phase.
"""
import argparse
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_projection_audit import response, zero


ROOT = Path(__file__).resolve().parents[2]
DELTAS = (".40024", ".40026")
G = D(".54776")
PROBES = (".10", ".14", ".61")
SPANS = ((".10", ".14"), (".26", ".61"))
RUNS = ((90, "1e-9"), (130, "1e-11"))


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def central4(f, t, h):
    """Derivative at t by cancelling the O(h**2) central difference error."""
    return (8*(f(t+h)-f(t-h))-(f(t+2*h)-f(t-2*h)))/(12*h)


def crossing(delta, coupling, span, step):
    """Find a local zero and shift the ring pair before evaluating a6."""
    def low(t):
        return response(t, delta, n=3, degree=2)

    def shift(t):
        return low(t)["g_local"]-coupling

    a, b = map(D, span)
    t = zero(shift, a, b)
    require(a < t < b, "root left its search interval")
    coefficients = response(t, delta, n=4, degree=3)
    r = 1/(16*coupling**2)+coefficients["a2"]
    require(abs(r) < D("1e-45"), "residual with alternate ring pair")
    slope = central4(shift, t, step)
    r_t = central4(lambda y: low(y)["a2"], t, step)
    require(abs(slope/(8*coupling**3)-r_t) < D("1e-25"), "thermal derivative mismatch")
    require(shift(a)*slope < 0 < shift(b)*slope, "direction of crossing")
    require(coefficients["a6"] > 0, "unexpected sextic sign")
    result = dict(T=t, **coefficients, r=r, r_T=r_t, dg_local_dT=slope,
                  dT_dg_local=1/slope, left_g_shift=shift(a), right_g_shift=shift(b))
    if coefficients["a4"] > 0:
        # h^2 ~ -r/(2*a4), phi=h/(4*g). Valid at a continuous onset only.
        result["conditional_phi_squared_slope_abs"] = abs(r_t)/(32*coupling**2*coefficients["a4"])
    return result


def trial(delta, precision, step):
    with localcontext() as ctx:
        ctx.prec = precision
        cuts = [crossing(delta, G, span, D(step)) for span in SPANS]
        require(cuts[0]["r_T"] < 0 < cuts[1]["r_T"], "wrong directions")
        require(all(c["a4"] > 0 for c in cuts), "negative quartic at target crossing")
        probes = []
        for t, expected in zip(map(D, PROBES), (1, -1, 1), strict=True):
            values = response(t, delta, n=4, degree=3)
            r = 1/(16*G**2)+values["a2"]
            require(expected*r > 0, "unexpected local sign at witness")
            probes.append(dict(T=t, r=r, **values))
        return dict(precision=precision, step=step, crossings=cuts, probes=probes)


def drift(pairs):
    shift = {}
    for a, b in pairs:
        require(a.keys() == b.keys(), "different observables")
        for key in a:
            shift[key] = max(shift.get(key, D(0)), abs(a[key]-b[key]))
    require(max(shift.values()) < D("1e-24"), "insufficient precision or step convergence")
    return shift


def check(delta):
    low, high = [trial(delta, p, step) for p, step in RUNS]
    with localcontext() as ctx:
        ctx.prec = RUNS[-1][0]
        changes = drift((a, b) for key in ("crossings", "probes")
                        for a, b in zip(low[key], high[key], strict=True))
    return dict(delta=delta, high=high, abs_drift=changes)


def evaluate():
    files = (Path(__file__).resolve(), Path(__file__).with_name("ft_tc_projection_audit.py"))

    def hashes():
        return {f.relative_to(ROOT).as_posix(): sha256(f.read_bytes()).hexdigest() for f in files}

    src = hashes()
    rows = [check(D(delta)) for delta in DELTAS]
    with localcontext() as ctx:
        ctx.prec = RUNS[-1][0]
        alternate = D(".54773")
        first = crossing(D(DELTAS[0]), alternate, SPANS[0], D(RUNS[-1][1]))
        require(first["a4"] < 0 and "conditional_phi_squared_slope_abs" not in first,
                "a local crossing was confused with a coexistence point")
    require(hashes() == src, "source drift")
    return dict(seed=None, python=platform.python_version(), hashes=src,
                base=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                             cwd=ROOT, text=True).strip(),
                J="-0.2", omega="1", g=G, precisions_and_steps=RUNS, spans=SPANS,
                method="cyclic traces by residues on rings 3,4 for roots and derivatives, "
                       "rings 4,5 for a2,a4,a6 and residuals",
                scope="numerical local checks only, no claim about global minima or uniqueness",
                rows=rows, negative_control=dict(delta=DELTAS[0], g=alternate, low_root=first))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    record = evaluate()
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(record, stream, indent=2, allow_nan=False, default=str)
        stream.write("\n")
    for row in record["rows"]:
        for entry in row["high"]["crossings"]:
            print(row["delta"], *(str(entry[k])[:19] for k in ("T", "a4", "a6", "dg_local_dT")))
