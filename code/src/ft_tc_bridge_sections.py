"""Isolate upper FT-TC roots in the bridge by two independent calculations.

The local certificate uses integer outward enclosures of the infinite-chain
responses. Periodic-ring residues give a separate numerical check at two
precisions. These individual crossings do not certify the intervening planes
or exclude lower free energies at nonzero displacement.
"""
import argparse
from decimal import Decimal as D, localcontext
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_enclosure import I, S, fmt, quartic_box, scaled
from ft_tc_projection_audit import response, zero
from ft_tc_sextic_box import sextic_box


ROOT = Path(__file__).resolve().parents[2]
UPPER = ROOT/"results/runs/2027-01-01-ft-tc-upper/sections.json"
POCKET = ROOT/"results/runs/2027-01-01-ft-tc-enclosure/certificate.json"
DELTAS = (".39", ".392", ".394", ".396", ".398", ".399", ".400",
          ".40005", ".4001", ".40012", ".40013")
TEMP = (".137", ".14", ".15", ".16", ".17", ".18", ".185")
SPANS = {"T": (".137", ".19"), "delta": (".39", ".40026")}
RADIUS = scaled("1e-30")
PRECISIONS = (90, 130)
STEPS = ("1e-9", "1e-11")


def require(valid, reason):
    if not valid:
        raise ArithmeticError(reason)


def coordinates(axis, fixed, free):
    if axis == "T":
        return free, fixed
    if axis == "delta":
        return fixed, free
    raise ValueError("unknown free coordinate")


def propose(axis, fixed):
    """Safeguarded Newton, used only to select the final endpoint probes."""
    lo, hi = map(scaled, SPANS[axis])
    mid = (lo+hi)//2
    for _ in range(32):
        t, d = coordinates(axis, fixed, I(mid))
        f = quartic_box(t, d, "beta" if axis == "T" else "delta")
        slope = -f.d/(t*t) if axis == "T" else f.d
        require(slope.lo > 0, "unexpected Newton slope")
        step = f.v/slope
        if step.mag() < RADIUS//10:
            return mid
        if f.v.lo > 0:
            hi = mid
        elif f.v.hi < 0:
            lo = mid
        else:
            raise ArithmeticError("insufficient precision in root proposal")
        candidate = mid - (step.lo+step.hi)//2
        mid = candidate if lo < candidate < hi else (lo+hi)//2
    raise ArithmeticError("no root proposal")


def enclose(axis, value):
    fixed = I(scaled(value))
    mid = propose(axis, fixed)
    box = I(mid-RADIUS, mid+RADIUS)
    lo, hi = map(scaled, SPANS[axis])
    require(lo < box.lo < box.hi < hi, "outside section")
    left, right = [quartic_box(*coordinates(axis, fixed, I(x))).v
                   for x in (box.lo, box.hi)]
    require(left.hi < 0 < right.lo, "unresolved or reversed crossing")
    t, d = coordinates(axis, fixed, box)
    qb, qd = (quartic_box(t, d, k) for k in ("beta", "delta"))
    thermal = -qb.d/(t*t)
    require(thermal.lo > 0 and qd.d.lo > 0, "not on descending upper branch")
    local = sextic_box(t, d)
    require(all(not v.sign() for v in (qb.v, qd.v, local["a4"])), "inconsistent zero")
    require(local["a2"].hi < 0 < local["a6"].lo, "unstable local coefficients")
    return dict(T=t.pair() if axis == "T" else value,
                delta=value if axis == "T" else d.pair(),
                signs=[left.pair(), right.pair()],
                F_T=thermal.pair(), F_delta=qd.d.pair(),
                curve_slope=(-qd.d/thermal).pair(),
                g=(1/(4*(-local["a2"]).sqrt())).pair(),
                **{name: v.pair() for name, v in local.items()})


def ring_tangent(t, d, h):
    """Fourth-order centred stencil in the two physical axes, not beta."""
    def derivative(dt, dd):
        def f(i):
            return response(t+i*dt, d+i*dd)["a4"]
        return (8*(f(1)-f(-1))-(f(2)-f(-2)))/(12*h)

    ft, fd = derivative(h, D(0)), derivative(D(0), h)
    return dict(F_T=ft, F_delta=fd, curve_slope=-fd/ft)


def ring_check(axis, value, target):
    """Re-solve the full span without using the certified location as a guess."""
    estimates = []
    with localcontext() as ctx:
        for precision, step in zip(PRECISIONS, STEPS, strict=True):
            ctx.prec = precision
            fixed = D(value)

            def quartic(x):
                return response(*coordinates(axis, fixed, x), n=3, degree=2)["a4"]

            root = zero(quartic, *map(D, SPANS[axis]))
            ends = [quartic(D(v)) for v in target[axis]]
            require(ends[0] < 0 < ends[1], "ring endpoint signs")
            # Change the ring pair after solving the quartic equation.
            t, d = coordinates(axis, fixed, root)
            local = response(t, d, n=4, degree=3)
            estimate = {axis: root, "g": local["g_local"], "a2": local["a2"],
                        "a4": local["a4"], "a6": local["a6"], **ring_tangent(t, d, D(step))}
            for name, x in estimate.items():
                a, b = map(D, target[name])
                require(a < x < b, f"{name} outside interval at {axis} section {value}")
            estimates.append(estimate)
        drift = {k: abs(estimates[0][k]-estimates[1][k]) for k in estimates[0]}
        require(max(drift[k] for k in (axis, "g", "a2", "a4", "a6")) < D("1e-45"),
                "unresolved residue calculation")
        require(max(drift.values()) < D("1e-27"), "unresolved tangent calculation")
        return dict(values={k: str(v) for k, v in estimates[1].items()},
                    endpoint_a4=[str(v) for v in ends],
                    abs_drift={k: str(v) for k, v in drift.items()})


def section(axis, value):
    row = enclose(axis, value)
    row["ring"] = ring_check(axis, value, row)
    return row


def check_seams(rows, isotherms, upper, pocket):
    """Check containment in the *upper* temperature root of the low-T window."""
    by_d = {scaled(r["delta"]): r for r in rows}
    by_t = {scaled(r["T"]): r for r in isotherms}
    up, = (r for r in upper["rows"] if scaled(r["delta"]) == scaled(".39"))
    line, = (r for r in pocket["pocket"] if scaled(r["delta"]) == scaled(".4001"))
    low, high = line["roots"]
    require([low["orientation"], high["orientation"]] == [-1, 1] and
            scaled(low["bracket"][1]) < scaled(high["bracket"][0]),
            "pocket branches exchanged")
    old = {".39": {k: up[k] for k in ("T", "g", "a6")},
           ".4001": dict(T=high["bracket"], g=high["local"]["g_local"],
                         a6=high["local"]["a6"])}
    for delta, data in old.items():
        for key, (a, b) in data.items():
            v, w = by_d[scaled(delta)][key]
            require(scaled(a) < scaled(v) < scaled(w) < scaled(b),
                    f"{key} misses previous enclosure at {delta}")
    # A [0.14,0.19] x [0.39,0.4001] panel misses a short section.
    require(scaled(".400") < scaled(by_t[scaled(".14")]["delta"][0])
            and scaled(by_t[scaled(".14")]["delta"][1]) < scaled(".4001"),
            "unexpected exit on the proposed bottom")
    require(scaled(".137") < scaled(by_d[scaled(".4001")]["T"][0])
            and scaled(by_d[scaled(".4001")]["T"][1]) < scaled(".14"),
            "missing low-temperature seam")
    require(scaled(".40013") < scaled(by_t[scaled(".137")]["delta"][0])
            and scaled(by_t[scaled(".137")]["delta"][1]) < scaled(".40026"),
            "unexpected exit on the extended bottom")
    return old


def evaluate():
    files = [Path(__file__).with_name("ft_tc_"+key+".py")
             for key in ("bridge_sections", "enclosure", "sextic_box", "projection_audit")]
    files += [UPPER, POCKET]

    def hashes():
        return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in files}

    before = hashes()
    rows = [section("T", d) for d in DELTAS]
    isotherms = [section("delta", t) for t in TEMP]
    for lines, axis in ((rows, "T"), (isotherms, "delta")):
        for a, b in zip(lines, lines[1:]):
            require(scaled(a[axis][0]) > scaled(b[axis][1]), "section ordering lost")
    seams = check_seams(rows, isotherms, json.loads(UPPER.read_bytes()),
                        json.loads(POCKET.read_bytes()))
    require(hashes() == before, "source or input changed")
    return dict(seed=None, J="-0.2", omega="1", scale=S,
                base=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                             cwd=ROOT, text=True).strip(),
                python=platform.python_version(), hashes=before, spans=SPANS,
                radius=fmt(RADIUS), curve_slope="dT/dDelta", precisions=PRECISIONS,
                derivative_steps=STEPS, rings=dict(root=[3, 4], coefficients=[4, 5]),
                scope="Local crossings only. Periodic-ring values and drifts are diagnostics.",
                previous_seam_boxes=seams, rows=rows, isotherms=isotherms)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    dest = parser.parse_args().output
    if dest.exists():
        raise FileExistsError(dest)
    data = evaluate()
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, allow_nan=False, indent=2)
        stream.write("\n")
    for row in data["rows"]+data["isotherms"]:
        print(row["delta"] if isinstance(row["delta"], str) else row["delta"][0][:18],
              row["T"] if isinstance(row["T"], str) else row["T"][0][:18],
              row["g"][0][:18], row["a6"][0][:18])
