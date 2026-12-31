"""Cover each fixed-T interval with sign or monotonicity certificates.

Every sign and stopping rule uses integers. Root search hints for two
turning points are independent of the tests for existence and uniqueness.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import platform
import subprocess

from ft_tc_enclosure import I, S, fmt, quartic_box, scaled
from ft_tc_sextic_box import sextic_box


TEMPS = (".247", ".253", ".255", ".256", ".257", ".2572", ".257474117",
         ".257474119", ".2575")
LEFT, RIGHT = scaled(".12"), scaled(".304")
WIDTH = scaled("1e-14")
ROOT = Path(__file__).resolve().parents[2]


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def taylor(mid, box, radius):
    """Taylor bounds on both a function and its derivative about the midpoint."""
    z = I(-radius, radius)
    z2 = I(0, (I(radius)*I(radius)).hi)
    return mid.v + mid.d*z + box.dd*z2/2, mid.d + box.dd*z


def isolate(sign, lo, hi, left_sign, right_sign):
    need(left_sign*right_sign == -1, "missing opposite endpoint signs")
    while hi-lo > WIDTH:
        mid = (lo+hi)//2
        s = sign(mid)
        need(s != 0, "insufficient precision during root refinement")
        if s == left_sign:
            lo = mid
        else:
            hi = mid
    return [fmt(lo), fmt(hi)]


def cover(fixed_value, variable="delta", span=None):
    fixed = I(scaled(fixed_value))
    need(variable in ("delta", "T"), "invalid coordinate")
    vertical = variable == "T"
    left, right = (scaled(".247"), scaled(".2575")) if vertical else (LEFT, RIGHT)
    if span is not None:
        left, right = map(scaled, span)
    need(left < right, "empty domain")

    def evaluate(domain):
        if not vertical:
            return quartic_box(fixed, domain)
        j = quartic_box(domain, fixed, "beta")
        beta = domain.inv()
        # d/dT = -beta^2 d/dbeta, including the beta derivative in d²/dT².
        return type(j)(j.v, -beta*beta*j.d, beta*beta*beta*(2*j.d + beta*j.dd))

    @lru_cache(None)
    def point(d):
        return evaluate(I(d))

    def sign(d):
        return point(d).v.sign()

    tiles = []
    roots = []

    def visit(a, b, depth):
        need(depth <= 36, "could not resolve sign or monotonicity")
        m = (a+b)//2
        if b-a > S//100:
            return split(a, b, m, depth)
        box = evaluate(I(a, b))
        v, slope = taylor(point(m), box, max(m-a, b-m))
        row = dict(span=[fmt(a), fmt(b)])
        if v.sign():
            row.update(method="Taylor", sign=v.sign(), range=v.pair())
        elif slope.sign() and sign(a) and sign(b):
            sa, sb = sign(a), sign(b)
            row.update(method="monotone", left=sa, right=sb, derivative=slope.pair())
            if sa != sb:
                need(slope.sign() == sb, "inconsistent derivative")
                bracket = isolate(sign, a, b, sa, sb)
                row["root"] = bracket
                roots.append(dict(bracket=bracket, orientation=sb))
            else:
                row["sign"] = sa
        else:
            return split(a, b, m, depth)
        tiles.append(row)

    def split(a, b, m, depth):
        visit(a, m, depth+1)
        visit(m, b, depth+1)

    visit(left, right, 0)
    end, current = left, sign(left)
    need(current != 0, "unresolved initial sign")
    for tile in tiles:
        a, b = map(scaled, tile["span"])
        need(a == end and a < b, "gap in cover")
        if "root" in tile:
            need(current == tile["left"], "inconsistent left sign")
            current = tile["right"]
        else:
            need(current == tile["sign"], "inconsistent cover sign")
        end = b
    need(end == right and current == sign(right), "incomplete cover")
    result = dict(variable=variable, span=[fmt(left), fmt(right)], left=sign(left),
                  right=sign(right), roots=roots, tiles=tiles)
    result["delta" if vertical else "T"] = fmt(fixed.lo)
    if [r["orientation"] for r in roots] == [-1, 1]:
        a, b = map(scaled, roots[0]["bracket"])
        c, d = map(scaled, roots[1]["bracket"])
        need(c > b and sign(b) == sign(c) == -1, "empty negative interval")
        result.update(negative=[fmt(b), fmt(c)], width=[fmt(c-b), fmt(d-a)])
    if sign(left) < 0 and [r["orientation"] for r in roots] == [1]:
        result["negative"] = [fmt(left), roots[0]["bracket"][0]]
    return result


def fold(kind, t0, d0, rt, rd):
    """Local two-coordinate test. Minimize F in Delta or beta.

    For each normal coordinate the derivative changes sign exactly once
    inside the box. The minimum must cross zero between the normal faces.
    """
    need(kind in ("peak", "touch"), "unknown fold")
    t, d = scaled(t0), scaled(d0)
    tbox = I(t-scaled(rt), t+scaled(rt))
    dbox = I(d-scaled(rd), d+scaled(rd))
    peak = kind == "peak"
    ax = "delta" if peak else "beta"
    tangent = quartic_box(tbox, dbox, ax)
    other = quartic_box(tbox, dbox, "beta" if peak else "delta")
    need(tangent.dd.lo > 0, "missing convexity")
    need(other.d.sign() == (-1 if peak else 1), "no normal monotonicity")
    # Both faces are ordered by increasing physical Delta or temperature.
    if peak:
        low_edge = quartic_box(tbox, I(dbox.lo), ax).d
        high_edge = quartic_box(tbox, I(dbox.hi), ax).d
        lower = quartic_box(I(tbox.lo), I(d), ax)
        upper = quartic_box(I(tbox.hi), I(d), ax)
        offset = dbox-I(d)
    else:
        # Larger T is the lower beta face.
        low_edge = quartic_box(I(tbox.hi), dbox, ax).d
        high_edge = quartic_box(I(tbox.lo), dbox, ax).d
        lower = quartic_box(I(t), I(dbox.lo), ax)
        upper = quartic_box(I(t), I(dbox.hi), ax)
        offset = tbox.inv()-I(t).inv()
    need(low_edge.hi < 0 < high_edge.lo, "stationary point not interior")
    # A negative test point suffices on one face. The opposite face has a
    # uniform positive lower bound by the supporting line of a convex function.
    support = upper.v + upper.d*offset
    need(lower.v.hi < 0 < support.lo, "minimum not bracketed")
    out = dict(T=tbox.pair(), delta=dbox.pair(), tangent=ax, second=tangent.dd.pair(),
               normal_partial=other.d.pair(), tangent_faces=[low_edge.pair(), high_edge.pair()],
               negative_witness=lower.v.pair(), upper_face_support=support.pair())
    beta = tbox.inv()
    if peak:
        out["kappa"] = (tangent.dd/(-2*other.d*beta*beta)).pair()
    else:
        out["T_second_at_fold"] = (tangent.dd*beta*beta*beta*beta).pair()
    return out


def turning_points():
    return dict(peak=fold("peak", ".257474118099587907277452689991", ".2130037832771691246674585",
                          "1e-22", "1e-14"),
                touch=fold("touch", ".12559936384996990429586048", ".40025851482672641502272443874207",
                           "1e-16", "1e-27"))


def check_local(t_range, d_range):
    temp, delta = (I(*map(scaled, r)) for r in (t_range, d_range))
    coefs = sextic_box(temp, delta)
    need(coefs["a2"].hi < 0 and coefs["a6"].lo > 0, "unresolved quadratic or sextic")
    need(coefs["a4"].sign() == 0, "fourth-order cross-check missed zero")
    gc = 1/((-coefs["a2"]).sqrt()*4)
    return dict(g_local=gc.pair(), **{k: v.pair() for k,v in coefs.items()})


def report(workers):
    src = Path(__file__).resolve()
    paths = [src, src.with_name("ft_tc_enclosure.py"), src.with_name("ft_tc_sextic_box.py")]
    folds = turning_points()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        lines = list(pool.map(cover, TEMPS))
        verticals = list(pool.map(cover, (".2", ".213"), ("T", "T")))
        low_t = (".1", ".115", ".12559936", ".136", ".14")
        low_d = (".4001", ".4002", ".40024", ".40025851", ".400258515", ".40026")
        low = list(pool.map(cover, low_t, ("delta",)*len(low_t),
                            ((".4001", ".4003"),)*len(low_t)))
        pocket = list(pool.map(cover, low_d, ("T",)*len(low_d), ((".1", ".14"),)*len(low_d)))
    for row in folds.values():
        row["local"] = check_local(row["T"], row["delta"])
    for row in lines+verticals+low+pocket:
        for r in row["roots"]:
            if row["variable"] == "T":
                r["local"] = check_local(r["bracket"], [row["delta"]]*2)
            else:
                r["local"] = check_local([row["T"]]*2, r["bracket"])
    return dict(seed=None, J="-0.2", omega="1", scale=str(S), domain=[fmt(LEFT), fmt(RIGHT)],
                resolution=fmt(WIDTH), folds=folds, lines=lines, verticals=verticals, low=low,
                pocket=pocket,
                source={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                python=platform.python_version(), workers=workers)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    doc = report(args.workers)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, allow_nan=False, indent=2)
        f.write("\n")
    for line in doc["lines"]:
        print(line["T"], len(line["tiles"]), line.get("negative"), line.get("width"))
