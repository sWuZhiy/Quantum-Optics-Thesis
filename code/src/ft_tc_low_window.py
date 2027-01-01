"""Recompute heating windows for two distinct longitudinal fields.

At T in [0.10,0.14], a companion small-x bound is required only where
a4<0 and alpha<=c_g. At T>=0.36 the Schur matrices are recomputed at
each Delta, with beta interpolation only. No hot-strip extrapolation.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import platform
import subprocess

import ft_tc_bridge_hot as hot
import ft_tc_scale_window as old
from ft_tc_bridge_thermal import alpha_range, box, cost, point, slabs
from ft_tc_enclosure import I, S, fmt, quartic_box, scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_rectangle import contiguous, transform
from ft_tc_scale_series import root
from ft_tc_upper_bounds import circle, enclose, show, spectral_bounds, square, tail
from ft_tc_upper_interp import Tensor

SETTINGS = (("0.4001", "0.00102", ".547662", ".547742"),
            ("0.4002", "0.00038", ".54770", ".54776"))
EDGES = (".10", ".14", ".36", ".601")


def thermal(d, g):
    ends = [alpha_range(point(t), d)-cost(g) for t in EDGES]
    demand([m.sign() for m in ends] == [-1,1,1,-1], "response edge signs")
    demand(0 < g.lo <= g.hi <= scaled(hot.G) and (2*g*g).hi < scaled(EDGES[-1]),
           "uncovered high temperature tail")
    strips = {mode: slabs(scaled(lo), scaled(hi), d, g, mode) for lo,hi,mode in
              zip(EDGES[:-1], EDGES[1:], ("cold","middle","hot"), strict=True)}
    return dict(T=EDGES, m=[z.pair() for z in ends], strips=strips,
                positive_min={k:fmt(min(scaled(r["positive"][0]) for r in rows))
                              for k,rows in strips.items()}, tail_start=(2*g*g).pair())


def confine(rect, cut, deficit):
    """Use each row's own beta, avoiding the rectangle-wide worst case."""
    rows = rect["coverage"]
    contiguous(rows, "s", -S, S)
    demand(0 < cut.lo == cut.hi < scaled(".3") and deficit.lo >= 0, "field cut")
    signs = []
    for row in rows:
        b = (60+10*box(row["s"]))/7
        contiguous(row["fields"], "x", 0, scaled("1.6"))
        demand(scaled(row["a_lower"]) > scaled(".2"), "field tail")
        gaps = []
        for cell in row["fields"]:
            x = box(cell["x"])
            demand(("ring" in cell) != ("schur" in cell), "unknown field test")
            if "ring" in cell:
                demand(x.lo > 0 and scaled(cell["ring"]) > 0, "power trace")
                continue
            s = cell["schur"]
            demand(x.hi <= scaled(".3") and all(scaled(s[k])>0 for k in hot.LABELS),
                   "cold Schur test")
            if x.hi >= cut.lo:
                gaps.append((I(max(x.lo,cut.lo))*point(s["det"])-16*b*deficit).lo)
        demand(gaps and min(gaps)>0, "unresolved field strip")
        signs.append(dict(s=row["s"], beta_max=fmt(b.hi), slack=fmt(min(gaps))))
    return signs


def threshold(d, seed, orientation):
    """Narrow an existing temperature bracket. Recheck signs outside the contracted root."""
    span = box(seed)
    def f(t):
        return quartic_box(t,d,"beta").v
    demand(f(I(span.lo)).sign()==orientation and f(I(span.hi)).sign()==-orientation,
           "reference orientation")
    t = root(span,f,lambda a:-quartic_box(a,d,"beta").d/(a*a))
    # Keep a small outward margin to make the endpoint signs unambiguous.
    pad = scaled("1e-36")
    t = I(t.lo-pad,t.hi+pad)
    values = [f(I(k)) for k in (t.lo,t.hi)]
    demand(span.lo<t.lo<t.hi<span.hi and t.hi-t.lo<3*pad and
           [v.sign() for v in values]==[orientation,-orientation], "refined bracket")
    return t,[v.pair() for v in values]


def cold(rect, summary, settings):
    label,cut,g0,g1 = settings
    d,g = point(label),box([g0,g1])
    demand(settings in SETTINGS, "unknown slice")
    touch = summary["folds"]["touch"]
    slopes = old.topology(rect,touch)
    deficit = point(slopes["F_delta_max"])*(box(touch["delta"])-d)
    signs = confine(rect,point(cut),deficit)
    seed, = [r for r in summary["widths"] if r.get("delta")==label and r["axis"]=="T"]
    low,f1 = threshold(d,seed["left"],1)
    high,f2 = threshold(d,seed["right"],-1)
    gl,gr = old.local_g(high,d),old.local_g(low,d)
    demand(scaled(EDGES[0])<low.lo<low.hi<high.lo<high.hi<scaled(EDGES[1]) and
           g.lo<gl.lo<gl.hi<gr.lo<gr.hi<g.hi, "critical temperatures or couplings")
    return dict(delta=label, cut=cut, g=g.pair(), T_minus=low.pair(), T_plus=high.pair(),
                F_brackets=[f1,f2], g_lower=gl.pair(), g_upper=gr.pair(), width=(gr-gl).pair(),
                deficit=deficit.pair(), confinement=signs, plan=thermal(d,g))


def hot_bounds():
    """Beta ellipse over both real longitudinal fields, no interpolation in Delta."""
    demand((hot.T0,hot.T1)==EDGES[2:] and 0<F(hot.Q)<=F("1.35") and
           0<=F(hot.C)<=F(".65"), "Schur constants")
    beta = 1/F(hot.T1),1/F(hot.T0)
    x,r = enclose(hot.END),enclose(hot.RADIUS)
    demand(0<x.lo<=x.hi and x.hi<r.lo and x.hi<=hot.XMAX*S,"hot domain")
    u = spectral_bounds(beta,tuple(F(z[0]) for z in SETTINGS),hot.RB,"beta",False)
    a = circle(u,enclose(".04"))
    b = circle(u,r)
    a["F"] = square(a["G"])/(square(2*enclose(hot.Q)*a["R"])*u["gap_min"]*u["beta_min"])
    b["det_over_x2"] = square(b["G"])/(r*(r-x))
    demand(a["F"].hi<hot.MF*S and
           max(b[k].hi for k in ("W","shift","trace","det_over_x2"))<hot.MFIELD*S,
           "ellipse majorants")
    errors = {}
    for name,m,budget in (("F",hot.MF,hot.F_ERR),("field",hot.MFIELD,hot.FIELD_ERR)):
        error = tail(hot.NB,hot.RB,m)
        demand(error<F(budget),"interpolation")
        errors[name] = dict(upper=fmt(enclose(error).hi), budget=budget)
    margin = 16*square(cost(point(hot.G)))*x
    demand(margin.lo>S, "far field")
    return dict(domain=show(u), small=show(a), large=show(b), error=errors,
                q=hot.Q, c=hot.C, degree=hot.DEGREE, beta_nodes=hot.NB,
                radius=str(hot.RB), x_end=hot.END, g_max=hot.G, tail_ratio=margin.pair())


def hot_node(job):
    label,i = job
    lo,hi = point(hot.T1).inv(),point(hot.T0).inv()
    t = 2/(lo+hi+(hi-lo)*hot.roots(hot.NB)[i])
    z = hot.ingredients(t,point(label),hot.DEGREE)
    p = hot.schur(z,point(hot.Q),point(hot.C),"outside")
    return [z["local"]["a4"]]+[v for k in hot.LABELS for v in p[k].t[2 if k=="det" else 0:]]


def heating(rows):
    layout = {"a4":1, **{k:hot.DEGREE+1-2*(k=="det") for k in hot.LABELS}}
    demand(len(rows)==hot.NB and all(len(r)==sum(layout.values()) for r in rows),"hot shape")
    digest = hashlib.sha256()
    for r in rows:
        digest.update((json.dumps([(v.lo,v.hi) for v in r],separators=(",",":"))+"\n").encode())
    data = transform(rows)
    j,tensors = 0,{}
    for name,count in layout.items():
        tensors[name] = Tensor([[col[j:j+count]] for col in data])
        j += count
    cells = hot.cover_beta(tensors)
    hot.audit(cells)
    return dict(nodes_sha256=digest.hexdigest(),cells=cells)


def sources():
    files = [Path(__file__).resolve().with_name("ft_tc_"+name+".py")
             for name in ("low_window","scale_series")]
    return {**old.sources(),**hot.sources(),**{f.relative_to(ROOT).as_posix():sha(f) for f in files}}


def run(workers):
    src = sources()
    rect,summary = old.read_prior()
    sections = [cold(rect,summary,s) for s in SETTINGS]
    bounds = hot_bounds()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for z in sections:
            rows = list(pool.map(hot_node,[(z["delta"],i) for i in range(hot.NB)]))
            z["hot"] = heating(rows)
            print(z["delta"],"hot beta bands",len(z["hot"]["cells"]),flush=True)
    demand(sources()==src,"source drift")
    return dict(seed=None, base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(), hashes=src, python=platform.python_version(), workers=workers,
                J="-0.2", omega="1", sections=sections, hot_bounds=bounds, passed=True,
                scope="At each listed Delta, T>=0.10. Cold x>=cut if alpha<=c_g, and "
                      "hot full-field exclusion if alpha<=c_g. For F<0 the smaller cold "
                      "fields require the companion arc calculation.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers",type=int,default=2)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.workers))
