"""Fixed-coupling heating path. Phases are read from a separate full-field audit.

The ordinate is the negative quadratic coefficient in D_g(h). Samples and
midpoint checks control rendering only, never global phase assignment.
"""
import argparse
from decimal import Decimal as D
import json
from pathlib import Path
import platform

import numpy as np

from ft_tc_enclosure import S, fmt, scaled
from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand


HERE = ROOT / "results/runs/2027-01-01-ft-tc-bridge"
INPUTS = (HERE / "thermal.json", HERE / "thermal-check.json")
CODE = [Path(__file__).resolve().with_name(f"ft_tc_{s}.py")
        for s in ("bridge_reentry_plot", "bridge_thermal", "enclosure", "global",
                  "global_report", "open_trace")]
DELTA, G = ".40024", ".54776"
SIZE, DPI, HEIGHT = (16, 8.1), 160, .46
PANELS = [(".10", ".601", ".0005", 1000, (-36, 7)),
          (".10", ".14", ".00005", 1000000, (-18, 66))]


def independent(check):
    demand(D(check["g"]) == D(G), "coupling mismatch")
    row, = (r for r in check["rows"] if D(r["delta"]) == D(DELTA))
    low, high = row["high"]["crossings"]
    # r in the local check is the opposite of the plotted response margin.
    demand(D(low["r_T"]) < 0 < D(high["r_T"]), "crossing directions")
    demand(min(D(v["a4"]) for v in (low, high)) > 0, "quartic at a crossing")
    return [D(v["T"]) for v in (low, high)]


def load():
    proof, check = (json.loads(f.read_bytes()) for f in INPUTS)
    for report in (proof, check):
        demand((D(report["J"]), D(report["omega"])) == (D("-.2"),1), "model mismatch")
        for name, digest in report["hashes"].items():
            file = (ROOT / name).resolve()
            demand(file.is_relative_to(ROOT) and sha(file) == digest, "stale input " + name)
    demand(proof["passed"] and INPUTS[1].relative_to(ROOT).as_posix() in proof["hashes"],
           "incomplete global exclusion")
    for key, value in (("g", G), ("delta", DELTA)):
        a,b = map(D, proof[key])
        demand(a <= D(value) <= b, "outside band")
    edges = list(map(D, proof["plan"]["edge_T"]))
    demand((edges[0], edges[-1]) == tuple(map(D, PANELS[0][:2])), "window mismatch")
    row, = (r for r in proof["rows"] if D(r["delta"]) == D(DELTA) and D(r["g"]) == D(G))
    roots = []
    for cut, control, direction in zip(row["crossings"], independent(check), (-1,1), strict=True):
        lo, hi = map(D, cut["T"])
        demand(lo <= control <= hi and hi-lo < D("1e-25"), "critical temperature mismatch")
        demand(cut["signs"] == [direction,-direction] and D(cut["a4"][0]) > 0,
               "expected continuous crossing")
        roots.append(float(lo))
    return roots, row, proof["base"]


def margins():
    from ft_tc_bridge_thermal import point, response
    d, g = point(DELTA), point(G)
    threshold = 1/(16*g*g)

    def evaluate(t):
        y = response(point(fmt(t)), d).v - threshold
        return (y.lo+y.hi)/(2*S)
    return evaluate


def sample(evaluate, roots):
    lines, checks = [], []
    for start, end, step, factor, (lo, hi) in PANELS:
        a, b, h = map(scaled, (start, end, step))
        knots = list(range(a, b+1, h))
        demand(knots[-1] == b and h % 2 == 0, "plot grid")
        xs = np.array([t/S for t in knots])
        ys = factor*np.array([evaluate(t) for t in knots])
        demand(lo < min(ys) and max(ys) < hi, "plot clips curve")
        mids = factor*np.array([evaluate(t+h//2) for t in knots[:-1]])
        error = max(abs(mids - (ys[:-1]+ys[1:])/2))*DPI*SIZE[1]*HEIGHT/(hi-lo)
        demand(error < .05, "increase sampling density")
        # Compare the sign at every knot with the verified phase path.
        inside = (roots[0] < xs) & (xs < roots[1])
        demand(np.all(np.where(inside, ys > 0, ys < 0)), "sign mismatch")
        for t in roots:
            if xs[0] < t < xs[-1]:
                i = xs.searchsorted(t)
                xs, ys = np.insert(xs, i, t), np.insert(ys, i, 0.)
        lines.append((xs, ys))
        checks.append(dict(T=[start,end], step=step, scale=factor, plotted=len(xs),
                           sampled_midpoint_error_px=float(error)))
    return lines, checks


def render(lines, roots, stream, dpi=DPI):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.ticker import FormatStrFormatter

    fonts = ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei")
    installed = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in fonts if f in installed), None)
    demand(font, "Chinese font required")
    ink, muted, warm, cool, purple = "#152F43", "#466073", "#AD481A", "#126E75", "#682A95"
    peach, aqua = "#FCE7CD", "#DDF1F2"
    mpl.rcParams.update({"font.family": [font, "DejaVu Sans"], "mathtext.fontset": "dejavusans",
                         "font.size": 12, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": "#A8BCC1",
                         "path.simplify":False})
    fig = plt.figure(figsize=SIZE, facecolor="white")
    fig.text(.052, .915, "固定耦合下的热重入", weight="bold", fontsize=22)
    fig.text(.955, .922, r"$\Delta=0.40024\qquad g=0.54776\qquad J=-0.2\qquad \omega=1$",
             color=muted, fontsize=14, ha="right")
    fig.text(.052, .85, "升温时，系统从正常相（NP）进入超辐射相（SR），再回到正常相。两次相变均为连续相变。",
             color=muted, fontsize=13)

    a, b = [fig.add_axes([left, .282, width, HEIGHT]) for left,width in ((.082,.473),(.645,.31))]
    t1, t2 = roots
    for ax, line, panel, title in zip((a,b), lines, PANELS,
            ("A   两次相变的温度位置", "B   低温放大图与第一次相变"), strict=True):
        start, end, _, factor, lim = panel
        first, last = float(start), float(end)
        ax.set(xlim=(first,last), ylim=lim)
        ax.set_title(title, loc="left", fontsize=13.5, weight="bold", pad=13)
        for left, right, name, face, color in ((first,t1,"NP",aqua,cool),
                                              (t1,min(last,t2),"SR",peach,warm),
                                              (t2,last,"NP",aqua,cool)):
            if left >= right:
                continue
            ax.axvspan(left, right, color=face, lw=0, zorder=0)
            ax.text((left+right)/2, .91, name, color=color, weight="bold",
                    fontsize=9 if ax is a and left == first else 13, ha="center",
                    va="center", transform=ax.get_xaxis_transform())
        ax.grid(axis="y", color="white", lw=1.15)
        ax.axhline(0, color=muted, lw=1.1, ls=(0,(4,3)), zorder=2)
        ax.plot(*line, color=ink, lw=2.25, zorder=4)
        for tc in roots:
            if tc < last:
                ax.axvline(tc, color=purple, lw=1.2, ls=(0,(3,3)), zorder=3)
                ax.plot(tc, 0, "o", ms=7, mfc="white", mec=purple, mew=2, zorder=5)
        ax.tick_params(length=0, pad=7, labelsize=11)
        ax.set_xlabel(r"温度 $T$", labelpad=10)
        power = len(str(factor))-1
        ax.set_ylabel(fr"响应裕量  $10^{{{power}}} m(T)$", labelpad=9)
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        for edge, spine in ax.spines.items():
            spine.set_visible(edge in ("bottom","left"))
            spine.set_linewidth(.65)
    a.set(xticks=[.10,.20,.30,.40,.50,.60], yticks=[-35,-30,-25,-20,-15,-10,-5,0,5])
    b.set(xticks=[.10,.11,.12,.13,.14], yticks=[-10,0,10,20,30,40,50,60])

    def point(ax, t, text, xy):
        ax.annotate(text, (t,0), xytext=xy, color=purple, fontsize=12.5, ha="center",
                    arrowprops=dict(arrowstyle="->", color=purple, shrinkB=6, lw=1.25,
                                    connectionstyle="arc3,rad=-.14"), zorder=6)

    point(a, t1, r"$T_{c1}$  见 B", (.178,-11))
    point(a, t2, fr"$T_{{c2}}\approx {t2:.8f}$", (.436,-19.5))
    point(b, t1, fr"$T_{{c1}}\approx {t1:.8f}$", (.109,26))
    fig.text(.052,.128,r"响应裕量  $m(T)=\alpha(T)-1/(16g^2)$，其中 $\alpha=-a_2$。"
             "图中未绘出腔位移或自由能。", fontsize=12.4)
    fig.text(.052,.064,r"$m>0$ 时零位移局部失稳。$m<0$ 区域的正常相由全局自由能比较确认。"
             "在相同温度下，B 图的纵轴读数为 A 图的 1000 倍。", fontsize=11.8, color=muted)
    fig.savefig(stream, format="png", dpi=dpi, metadata={"Script":sha(Path(__file__))})
    plt.close(fig)
    return dict(font=font, matplotlib=mpl.__version__, numpy=np.__version__,
                python=platform.python_version())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    image = parser.parse_args().output
    report = image.with_name(image.stem+"-plot.json")
    demand(image.suffix == ".png" and not image.exists() and not report.exists(), "fresh PNG required")
    hashes = {p.relative_to(ROOT).as_posix():sha(p) for p in (*INPUTS,*CODE)}
    roots, row, base = load()
    lines, checks = sample(margins(), roots)
    image.parent.mkdir(parents=True, exist_ok=True)
    with image.open("xb") as stream:
        software = render(lines, roots, stream)
    demand(all(sha(ROOT/k) == v for k,v in hashes.items()), "inputs changed")
    write(report, dict(seed=None, thermal_base=base, J="-0.2", omega="1",
                       g=row["g"], delta=row["delta"], T_c=[r["T"] for r in row["crossings"]],
                       phases=["NP","SR","NP"], vertical="m(T) = -a2(T) - 1/(16 g^2)",
                       rendering="Linear segments through interval midpoints and the two zeros. "
                                 "Phase labels require the global audit; no amplitude is plotted.",
                       diagnostics=checks, dpi=DPI, software=software, hashes=hashes,
                       image=image.name, sha256=sha(image)))


if __name__ == "__main__":
    main()
