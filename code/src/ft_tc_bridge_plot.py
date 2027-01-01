"""Plot the connected FT-TC onset locus only inside three checked windows.

The dashed guides are numerical interpolants. The combined certificate,
not the pixels of this image, determines which parts have been verified.
"""

import argparse
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.interpolate import CubicHermiteSpline

from ft_tc_enclosure import I, S, quartic_box, scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand
from ft_tc_upper_plot import CERT, SECTIONS, curve as upper_guide, load as load_upper

UPPER, LOW, HERE = (ROOT / "results/runs" / ("2027-01-01-ft-tc-" + name)
                    for name in ("upper", "global", "bridge"))
INPUTS = (SECTIONS, UPPER / "joined.json", LOW / "summary.json",
          LOW / "rectangle.json", HERE / "sections.json", HERE / "joined.json")
CODE = [Path(__file__).with_name(f"ft_tc_{s}.py")
        for s in ("bridge_plot", "upper_plot", "enclosure", "global_report", "open_trace")]
DPI = 160
SIZE = (16, 8.1)
WIDTH, HEIGHT = .255, .455


def mid(bounds):
    if isinstance(bounds, str):
        return float(bounds)
    a, b = map(float, bounds)
    demand(a <= b, "reversed interval")
    return (a + b) / 2


def domain(doc):
    return tuple(map(float, doc["T"] + doc["delta"]))


def load():
    up, old, summary, low, new, combined = (json.loads(p.read_bytes()) for p in INPUTS)
    demand(combined["passed"] is True, "unverified connection")
    demand(tuple(map(float, combined["bounds"])) == (.137, .19, .39, .40026),
           "bridge domain")
    demand(domain(old) == (.185, .26, .12, .39), "upper domain")
    demand(domain(low) == (.1, .14, .4001, .40026), "low domain")
    # The joined audit records both endpoint windows, the added sections
    # and the bridge proof. Do not reuse its flag after inputs change.
    keys = {p.relative_to(ROOT).as_posix() for p in INPUTS[1:-1]}
    demand(keys <= combined["hashes"].keys(), "missing bridge input")
    for name, digest in combined["hashes"].items():
        source = (ROOT / name).resolve()
        demand(source.is_relative_to(ROOT) and sha(source) == digest,
               "stale bridge audit at " + name)
    for model in (up, old, summary, low["model"], new, combined):
        demand((float(model["J"]), float(model["omega"])) == (-.2, 1), "model mismatch")
    return summary, new


def guide(points):
    """The last two axes are respectively root and tangent in the given frame."""
    keys = sorted(points)
    values, slopes = zip(*(points[x] for x in keys))
    return CubicHermiteSpline(keys, values, slopes, extrapolate=False)


def midpoint_check(upper, tail):
    """One Newton step at each knot midpoint, measured in displayed pixels.

    These are sampling diagnostics only. They never enter the sign proof.
    """
    shifts = {"A": [], "B": [], "C": []}
    for curve in (upper, tail):
        for x in (curve.x[:-1]+curve.x[1:])/2:
            y = float(curve(x))
            temp, delta = (y, x) if curve is upper else (x, y)
            t, d = I(scaled(str(temp))), I(scaled(str(delta)))
            f = quartic_box(t, d, "beta" if curve is upper else "delta")
            demand(f.d.sign(), "midpoint correction ill-conditioned")
            shift = f.v.mag()/f.d.mag()
            if curve is upper:
                shifts["A"].append(shift*temp**2*DPI*SIZE[1]*HEIGHT/.16)
            else:
                pixels = shift*DPI*SIZE[0]*WIDTH
                shifts["A"].append(pixels/.287)
                if temp >= .137:
                    shifts["B"].append(pixels/.01026)
                if .124 <= temp <= .144 and delta >= .39996:
                    shifts["C"].append(pixels/.00030)
    demand(all(max(v) < .05 for v in shifts.values()), "refine plot guide")
    return {k: dict(samples=len(v), max_newton_shift_px=float(max(v))) for k,v in shifts.items()}


def contours(summary, new):
    folds = summary["folds"]
    dp, tp = map(mid, (folds["peak"]["delta"], folds["peak"]["T"]))
    dt, tt = map(mid, (folds["touch"]["delta"], folds["touch"]["T"]))
    arc, _, prev_dp, prev_tp, _ = load_upper()
    demand(abs(dp-prev_dp) < 1e-13 and abs(tp-prev_tp) < 1e-13, "peak mismatch")
    upper = upper_guide(arc, dp)

    # Switch to Delta(T) near the vertical tangent to avoid splitting the
    # low-temperature turning point into two poorly conditioned T(Delta) curves.
    points = {}
    for w in summary["widths"]:
        if w["axis"] == "T":
            for key in ("left", "right"):
                points[mid(w[key])] = mid(w["delta"])
    points[tt] = dt
    top = arc[.39][0]
    bottom = max(t for t, d in points.items() if d == .4001)
    across = {mid(r["T"]): mid(r["delta"]) for r in new["isotherms"]}
    left = across[.14]
    demand(.4 < left < .4001 and .137 < bottom < .14, "missing corner geometry")
    anchors = {mid(r["delta"]): mid(r["T"]) for r in new["rows"]}
    demand(abs(anchors[.39]-top) < 1e-13 and abs(anchors[.4001]-bottom) < 1e-13,
           "reference mismatch at seams")
    # The old and new boxes enclose the same higher T root on Delta=.4001.
    # Use the new, narrower one only. Adjacent floating-point approximations
    # of one root would introduce an artificial oscillation of the spline.
    points.pop(bottom)
    bottom = anchors[.4001]
    points.update({t: d for d, t in anchors.items()})
    points.update(across)
    demand(min(points) < tt < bottom < top and max(points) == top, "endpoint order")
    derivatives, residual = {}, 0.
    for t, d in points.items():
        temp, delta = I(scaled(repr(t))), I(scaled(repr(d)))
        f = quartic_box(temp, delta)
        demand(f.d.lo > 0, "wrong longitudinal tangent")
        residual = max(residual, f.v.mag()/S)
        slope = quartic_box(temp, delta, "beta").d / (temp*temp*f.d)
        derivatives[t] = d, (slope.lo + slope.hi) / (2*S)
    demand(residual < 1e-14, "sampled contour inconsistent with quartic")
    derivatives[tt] = dt, 0.
    tail = guide(derivatives)
    yy = np.linspace(min(points), top, 5001)
    demand(np.all(tail(yy, 1)*(tt - yy) > 0), "unexpected low-temperature turn")
    return upper, tail, dict(peak=[dp, tp], touch=[dt, tt], upper_seam=[.39, top],
                             plan_edge=[left, .14], low_seam=[.4001, bottom],
                             max_anchor_residual=residual)


def plot(upper, tail, info, output):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import FormatStrFormatter

    fonts = ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei")
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in fonts if f in available), None)
    demand(font, "Chinese font required")
    ink, muted, warm, cool, purple = "#152F43", "#466073", "#AD481A", "#126E75", "#682A95"
    peach, aqua = "#FCE7CD", "#DDF1F2"
    mpl.rcParams.update({"font.family": [font, "DejaVu Sans"], "mathtext.fontset": "dejavusans",
                         "font.size": 12, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": "#A8BCC1"})
    fig = plt.figure(figsize=SIZE, facecolor="white")
    fig.text(.052, .914, "上支三临界线如何接入低温切触区", fontsize=22, weight="bold")
    fig.text(.052, .853, r"每一点固定纵场 $\Delta$ 和温度 $T$，逐渐增大耦合 $g$。"
             "色块表示首次进入超辐射相的相变阶数，白色区域未在本图中判阶。", fontsize=13, color=muted)
    fig.text(.956, .92, r"$J=-0.2\quad \omega=1$", fontsize=14, color=muted, ha="right")
    a, b, c = [fig.add_axes([x, .29, WIDTH, HEIGHT]) for x in (.067, .388, .709)]
    dp, tp = info["peak"]
    dt, tt = info["touch"]
    left, _ = info["plan_edge"]
    _, top = info["upper_seam"]
    _, bottom = info["low_seam"]
    style = dict(lw=1.85, color=ink, ls=(0, (4, 2.5)), zorder=3)

    def offset(d):
        return 1e5*(d-.4)

    def layer(ax, vmin, vmax, xmin, xmax):
        """Clip shading on every boundary, including the corner shared by two panels."""
        yy = np.unique(np.r_[np.linspace(vmin, vmax, 701),
                            [v for v in (bottom, tt, top, *tail.x) if vmin < v < vmax]])
        dd = np.clip(tail(np.clip(yy, tail.x[0], top)), xmin, xmax)
        if ax is c:
            xmin, dd, xmax = offset(xmin), offset(dd), offset(xmax)
        ax.fill_betweenx(yy, xmin, dd, color=peach, lw=0)
        ax.fill_betweenx(yy, dd, xmax, color=aqua, lw=0)

    def point(ax, d, t, turn=False):
        ax.plot(d, t, "*" if turn else "o", ms=16 if turn else 7, zorder=6,
                mec="white" if turn else purple, mew=1 if turn else 1.9,
                mfc=purple if turn else "white", clip_on=False)

    def arrow(ax, text, target, origin, ha="left"):
        ax.annotate(text, target, xytext=origin, color=purple, fontsize=10.8, ha=ha,
                    arrowprops=dict(arrowstyle="->", color=purple, shrinkB=5, lw=1.15,
                                    connectionstyle="arc3,rad=-.13"), zorder=7)

    xx = np.sort(np.r_[np.linspace(.12, .39, 1001), dp])
    a.fill_between(xx, .185, upper(xx), color=peach, lw=0)
    a.fill_between(xx, upper(xx), .26, color=aqua, lw=0)
    a.plot(xx, upper(xx), **style)
    for ax in (a, b, c):
        if ax is not b:
            layer(ax, .1, .137, .4001, .40026)
        layer(ax, .137, .19, .39, .40026)
        yy = np.unique(np.r_[np.linspace(tail.x[0], top, 2801), tail.x])
        ax.plot(offset(tail(yy)) if ax is c else tail(yy), yy, **style)
        ax.tick_params(length=0, pad=7, labelsize=10.5)
        ax.set_xlabel(r"纵场 $\Delta$" if ax is not c else r"纵场偏移 $10^5(\Delta-0.4)$", labelpad=10)
        ax.grid(axis="y", color="white", lw=1.1)
        for edge, spine in ax.spines.items():
            spine.set_visible(edge in ("bottom", "left"))
            spine.set_linewidth(.6)
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    a.set_title("A   三个窗口的覆盖范围", loc="left", weight="bold", pad=13)
    a.set(xlim=(.12, .407), ylim=(.10, .26), xticks=[.12,.18,.24,.30,.36,.39],
          yticks=[.10,.14,.185,.21,.235,.26])
    a.set_ylabel(r"温度 $T$", labelpad=9)
    point(a, dp, tp, True)
    arrow(a, "上支拱顶", (dp, tp), (.15,.23))
    arrow(a, "新增区域见 B", (.395,.162), (.205,.161))
    arrow(a, "低温切触见 C", (dt,tt), (.205,.122))
    point(a, dt, tt, True)
    b.set_title("B   连接上支与低温区", loc="left", weight="bold", pad=13)
    b.set(xlim=(.39,.40026), ylim=(.137,.19), xticks=[.39,.393,.396,.399],
          yticks=[.137,.15,.16,.17,.18,.19])
    point(b, .39, top)
    arrow(b, r"$\Delta=0.39$" + "  上支窗口右界", (.39,top), (.393,.186))
    b.text(.397,.174,"连续",color=cool,weight="bold",fontsize=14)
    b.text(.392,.153,"一级",color=warm,weight="bold",fontsize=14)
    arrow(b, "见 C", (.40008,.139), (.396,.141))
    c.set_title("C   切触点上方的接缝", loc="left", weight="bold", pad=13)
    c.set(xlim=(-4,26), ylim=(.124,.144), xticks=[-4,0,5,10,15,20,26],
          yticks=[.124,.128,.132,.137,.14,.144])
    c.axhline(.14, color=muted, lw=1.1, ls=":")
    c.axvline(10, color=muted, lw=1.1, ls=":")
    seg = np.linspace(bottom,.14,401)
    c.plot(offset(tail(seg)), seg, lw=4.3, color=purple, zorder=4)
    point(c,offset(left),.14)
    point(c,10,bottom)
    arrow(c,r"$T=0.14$", (offset(left),.14), (-2.7,.1421))
    arrow(c,r"$\Delta=0.4001$", (10,bottom), (12,.1414))
    point(c,offset(dt),tt,True)
    arrow(c,"低温切触", (offset(dt),tt), (12,.1261))

    fig.text(.052, .131, "接缝两端", fontsize=13, color=purple, weight="bold")
    fig.text(.149, .131, fr"原定温度下限  $(\Delta,T)\approx({left:.8f},\,0.14)$",
             fontsize=12.2)
    fig.text(.526, .131, fr"低温区上根  $(\Delta,T)\approx(0.4001,\,{bottom:.8f})$",
             fontsize=12.2)
    handles = [Patch(facecolor=peach, label="一级起始"),
               Patch(facecolor=aqua, label="连续起始"),
               Line2D([], [], **style, label=r"$a_4=0$ 的插值示意"),
               Line2D([], [], color=purple, lw=4, label="下探至低温窗口补齐的线段"),
               Line2D([], [], color=purple, marker="*", ls="", ms=14, label="投影转折点")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=11.7,
               bbox_to_anchor=(.5,.019), columnspacing=2.5)
    with output.open("xb") as stream:
        fig.savefig(stream, format="png", dpi=DPI, metadata={"Script":sha(Path(__file__))})
    plt.close(fig)
    return dict(font=font, matplotlib=mpl.__version__, scipy=scipy.__version__,
                numpy=np.__version__, python=platform.python_version())


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, required=True)
    target = cli.parse_args().output
    report = target.with_name(target.stem + "-plot.json")
    demand(target.suffix == ".png" and not target.exists() and not report.exists(), "fresh PNG required")
    csv = ROOT / json.loads(SECTIONS.read_bytes())["csv"]
    hashes = {p.relative_to(ROOT).as_posix():sha(p) for p in (*INPUTS, CERT, csv, *CODE)}
    summary, sections = load()
    upper, tail, info = contours(summary, sections)
    checks = midpoint_check(upper, tail)
    target.parent.mkdir(parents=True, exist_ok=True)
    versions = plot(upper, tail, info, target)
    demand(all(sha(ROOT/k)==v for k,v in hashes.items()), "inputs changed")
    write(report, dict(seed=None, J="-0.2", omega="1", sections_base=sections["base"],
                       hashes=hashes, software=versions,
                       interpolation="Cubic Hermite, illustration only", landmarks=info,
                       midpoint_checks=checks, dpi=DPI, image=target.name, sha256=sha(target)))


if __name__ == "__main__":
    main()
