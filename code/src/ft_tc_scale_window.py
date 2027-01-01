"""Two thermal entry thresholds and their merger in the FT-TC model.

Re-use the audited cold and hot certificates for nonzero-field exclusion.
All T, Delta and g intervals, including the band between the two thresholds,
are continuous. Independent point estimates do not enter any sign decision.
"""
import argparse
from pathlib import Path
import subprocess

import ft_tc_bridge_hot as hot
from ft_tc_bridge_join import record
from ft_tc_bridge_thermal import COLD, alpha_range, box, cost, point, response, slabs
from ft_tc_enclosure import I, S, ZERO, fmt, quartic_box, scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_pair_trace import trace
from ft_tc_rectangle import contiguous
from ft_tc_upper_join import verified

PREV = COLD.parent/"2027-01-01-ft-tc-bridge"
D = box([".40024", ".40026"])
G = box([".54770", ".54777"])
TS = box([".1196", ".131"])
X = point(".00012")
EDGES = (".10", ".14", ".36", ".601")
MODULES = ("scale_window", "bridge_thermal", "bridge_hot", "bridge_join",
           "enclosure", "global_report", "open_trace", "rectangle",
           "upper_join", "pair_trace", "sextic_box")


def read_prior():
    joined = verified(PREV/"joined.json")
    demand(joined["passed"] and all((COLD/f).relative_to(ROOT).as_posix() in joined["hashes"]
           for f in ("rectangle.json", "summary.json")), "old joins")
    rect = record(COLD/"rectangle.json")
    summary = verified(COLD/"summary.json")
    demand(rect["model"] == dict(J="-0.2", omega="1") and
           rect["T"] == ["0.1", "0.14"] and rect["delta"] == ["0.4001", "0.40026"] and
           rect["fold_delta"] == joined["fold_delta"] == summary["folds"]["touch"]["delta"],
           "cold certificate domain")
    warm = verified(PREV/"hot.json")
    demand(warm["bounds"] == [EDGES[2], EDGES[3], ".40024", ".40026"] and
           scaled(warm["g_max"]) == G.hi and warm["analytic"] == hot.bounds() and
           (warm["q"], warm["c"], warm["x_end"]) == (hot.Q, hot.C, hot.END) and
           warm["grid"] == [hot.NB, hot.ND] and warm["degree"] == hot.DEGREE and
           warm["hashes"] == hot.sources(), "hot certificate domain")
    hot.audit(warm["cells"])
    return rect, summary


def temperature_plan(d=D, g=G):
    """Only the central strip uses a strict m bound, both outer strips use slopes."""
    demand(D.lo <= d.lo <= d.hi <= D.hi and G.lo <= g.lo <= g.hi <= G.hi,
           "outside thermal window")
    edge = [alpha_range(point(t), d)-cost(g) for t in EDGES]
    demand([m.sign() for m in edge] == [-1, 1, 1, -1], "temperature signs")
    demand((2*g*g).hi < scaled(EDGES[-1]), "uncovered high temperature tail")
    strips = {mode: slabs(scaled(a), scaled(b), d, g, mode) for a,b,mode in
              zip(EDGES[:-1], EDGES[1:], ("cold", "middle", "hot"), strict=True)}
    return dict(T=EDGES, m=[m.pair() for m in edge], strips=strips,
                positive_min={k:fmt(min(scaled(z["positive"][0]) for z in v))
                              for k,v in strips.items()}, tail_start=(2*g*g).pair())


def topology(rect, touch):
    """Convex center in beta, bounded slopes on both sides, transverse monotonicity."""
    rows = rect["topology"]["tiles"]
    contiguous(rows, "s", -S, S)
    demand([r["kind"] for r in rows[:2]] == ["falling", "convex"] and len(rows)>2
           and all(r["kind"] == "rising" for r in rows[2:]), "slope layout")
    demand(box(rows[0]["partial"]).hi < 0 and all(box(r["partial"]).lo>0 for r in rows[1:])
           and all(box(r["F_delta"]).lo>0 for r in rows), "orientation")
    demand(len(rect["topology"]["ends"]) == 2 and
           all(box(k).lo>0 for k in rect["topology"]["ends"]), "endpoints")
    dc,tc = box(touch["delta"]),box(touch["T"])
    s = (7/tc-60)/10
    core = box(rows[1]["s"])
    demand(core.lo<s.lo<=s.hi<core.hi and D.lo<dc.lo<=dc.hi<D.hi and
           TS.lo<tc.lo<=tc.hi<TS.hi and s.pair()==rect["fold_s"], "touch position")
    # F_beta in the convex row is bracketed by its values on the neighboring rows.
    fb = max(box(r["partial"]).mag() for r in rows if r["kind"]!="convex")
    fd = max(box(r["F_delta"]).hi for r in rows)
    # F(T, Delta_touch)>=0 over all T in the cold rectangle.
    deficit = I(fd)*(dc-I(D.lo))
    return dict(F_beta_abs=fmt(fb), F_delta_max=fmt(fd), deficit=fmt(deficit.hi))


def confinement(rect, beta, deficit, x=X):
    """Exclude every x>=X at m<=0, including where the quartic turns negative."""
    rows = rect["coverage"]
    contiguous(rows, "s", -S, S)
    demand(0<x.lo==x.hi<scaled(".3") and deficit.lo>=0, "invalid field strip")
    gaps = []
    for row in rows:
        contiguous(row["fields"], "x", 0, scaled("1.6"))
        demand(scaled(row["a_lower"])>scaled(".2"), "far field")
        for cell in row["fields"]:
            z = box(cell["x"])
            demand(("ring" in cell)!=("schur" in cell), "field criterion")
            if "ring" in cell:
                demand(z.lo>0 and scaled(cell["ring"])>0, "periodic sign")
                continue
            test = cell["schur"]
            demand(z.hi<=scaled(".3") and all(scaled(test[k])>0 for k in
                   ("W","shift","trace","det")), "Schur sign")
            if z.hi>=x.lo:
                # The saved 'det' is H after both analytically known terms are removed.
                gaps.append((I(max(z.lo, x.lo))*point(test["det"])-16*beta*deficit).lo)
    demand(gaps and min(gaps)>0, "field gap")
    return fmt(min(gaps))


def contour(ts=TS, d=D):
    """Real Delta, beta discs of radius 0.6. All bounds normalized to the down state."""
    beta, rb, h = ts.inv(), point(".6"), point(".22")
    b, dd, hh = point("7"), point(".4"), point(".29")
    demand((beta-rb).lo>b.hi and (beta+rb).hi<9*S and d.lo>=dd.hi and
           9*h.hi<7*hh.lo, "complex neighborhood")
    w = (-b*point(".6")).exp()
    v = (-b*dd).exp()
    demand((v+w).hi<scaled(".08"), "constant block")
    norm = (b*(dd+point(".4"))).exp()
    z0 = trace(b, dd, ZERO, ZERO)
    z1 = trace(b, dd, hh, ZERO)
    z2 = trace(b, dd, hh, hh)
    off = (z1-z0)/norm
    diag = ((z2-2*z1+z0)/norm).sqrt()
    gap = point(".32")*(point(".6")-diag)-off
    demand(off.lo>0 and diag.hi<scaled(".6") and gap.lo>0, "Schur contour")
    # Sharper zero-field log bound: on |lambda-1|=.0003 use
    # |lambda-1| |lambda-v| > |w|^2 for the 2x2 constant-path matrix.
    r = point(".0003")
    zero_gap = r*(1-r-v)-w*w
    log_bound = point(".512")
    demand(zero_gap.lo>0 and (log_bound.exp()*point(".6")*(1-r)).lo>S,
           "zero-field isolation")
    ratio = X/(h*h)
    tail = log_bound*(1+beta/rb)*ratio*ratio/(h*h-X)
    return dict(beta=beta.pair(), radius_beta=fmt(rb.lo), radius_h=fmt(h.lo),
                Schur_gap=fmt(gap.lo), zero_gap=fmt(zero_gap.lo),
                log_bound=fmt(log_bound.hi), tail_upper=fmt(tail.hi))


def monotonicity(rect, topo):
    disk = contour()
    beta = TS.inv()
    gap = confinement(rect, beta, point(topo["deficit"]))
    knots = [TS.lo+i*(TS.hi-TS.lo)//128 for i in range(129)]
    derivatives = [response(I(l,r),D).d for l,r in zip(knots,knots[1:])]
    alpha_t = I(min(z.lo for z in derivatives), max(z.hi for z in derivatives))
    loss = point(topo["F_beta_abs"])*beta*beta*X+point(disk["tail_upper"])
    rt = alpha_t+I(-loss.hi,loss.hi)
    demand(rt.lo>0, "small-field monotonicity")
    return dict(T=TS.pair(), x_max=fmt(X.lo), contour=disk,
                confinement_slack=gap, alpha_T=[v.pair() for v in derivatives],
                R_T=rt.pair(), alpha_T_full=alpha_t.pair())


def local_g(t,d):
    return 1/(4*alpha_range(t,d).sqrt())


def thresholds(summary):
    """Enclose the entire root set and locate its two endpoints at Delta=0.40024."""
    f = [quartic_box(I(t), I(D.lo)).v for t in (TS.lo,TS.hi)]
    demand(all(v.lo>0 for v in f), "F at band edges")
    # alpha is strictly increasing. The two cost tests use the extreme g's.
    tests = [alpha_range(I(t), D)-cost(I(g)) for t,g in ((TS.lo,G.hi),(TS.hi,G.lo))]
    demand(tests[0].lo>0 and tests[1].hi<0, "threshold outside g band")
    axis = I(local_g(I(TS.hi), D).lo, local_g(I(TS.lo), D).hi)
    demand(G.lo<axis.lo<axis.hi<G.hi, "g envelope")
    line, = [r for r in summary["widths"] if r.get("delta")=="0.40024"]
    low,high = map(box, (line["left"],line["right"]))
    demand(TS.lo<low.lo<low.hi<high.lo<high.hi<TS.hi, "reference roots")
    checks = [quartic_box(I(t), I(D.lo)).v for t in (low.lo,low.hi,high.lo,high.hi)]
    demand([z.sign() for z in checks] == [1,-1,-1,1], "reference orientation")
    smaller = local_g(high, I(D.lo))
    larger = local_g(low, I(D.lo))
    demand(axis.lo<=smaller.lo<smaller.hi<larger.lo<larger.hi<=axis.hi, "coupling order")
    fold = summary["folds"]["touch"]
    gstar = local_g(box(fold["T"]), box(fold["delta"]))
    old = box(fold["g_local"])
    demand(old.lo<gstar.lo<=gstar.hi<old.hi and axis.lo<gstar.lo<=gstar.hi<axis.hi,
           "fold g at merger")
    return dict(g_envelope=axis.pair(), m_at_extremes=[z.pair() for z in tests],
                F_edges=[z.pair() for z in f],
                example=dict(delta=fmt(D.lo), T_minus=low.pair(), T_plus=high.pair(),
                             g_lower=smaller.pair(), g_upper=larger.pair(),
                             F_endpoints=[z.pair() for z in checks]),
                touch=dict(T=fold["T"], delta=fold["delta"], g=gstar.pair()))


def sources():
    files = [COLD/"rectangle.json",COLD/"summary.json",PREV/"joined.json",PREV/"hot.json"]
    files += [Path(__file__).resolve().with_name("ft_tc_"+s+".py") for s in MODULES]
    return {p.relative_to(ROOT).as_posix():sha(p) for p in files}


def run():
    manifest = sources()
    rect,summary = read_prior()
    topo = topology(rect, summary["folds"]["touch"])
    plan = temperature_plan()
    mono = monotonicity(rect, topo)
    ends = thresholds(summary)
    demand(manifest == sources(), "inputs changed")
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
                J="-0.2",omega="1",seed=None,hashes=manifest,delta=D.pair(),g=G.pair(),
                passed=True,plan=plan,topology=topo,monotonic=mono,thresholds=ends,
                scope="NP/SR at T>=0.10. Below touch, first-order entry iff g_lower<g<g_upper. "
                      "At touch, only one sixth-order entry. Above touch, all continuous. "
                      "Every exit continuous. No assertion on internal SR transitions.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",required=True,type=Path)
    out = cli.parse_args().output
    if out.exists():
        raise FileExistsError(out)
    data = run()
    out.parent.mkdir(parents=True,exist_ok=True)
    write(out,data)
    print(data["monotonic"]["R_T"],data["thresholds"]["g_envelope"])
