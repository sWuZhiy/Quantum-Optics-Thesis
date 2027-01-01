"""Four-panel audit of equilibrium jumps, finite rings and readout bounds."""
import argparse
import json
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for env in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[env] = "1"

from ft_tc_deep_series import Long, CODE
from ft_tc_global_report import sha, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import ROOT, box, provenance
from ft_tc_scale_series import mid
from ft_tc_upper_join import verified


def avg(interval):
    return sum(map(float, interval))/2


def collect(folder):
    files = [folder/(s+".json") for s in ("series10", "window", "slice", "slice_refined", "sides")]
    series, window, first, better, bounds = map(verified, files)
    demand(all(row["passed"] for row in (series, window, first, better, bounds)), "failed input")
    demand(series["order"] == 10 and bounds["sampling"]["per_side"] == 101, "order or shots")
    label = "0.40005"
    stage, = [k for k in series["cases"] if k["delta"] == label]
    region, = [k for k in window["sections"] if k["delta"] == label]
    row, = [k for k in series["rows"] if k["delta"] == label]
    curve = Long(row)
    left, right = [mid(box(region[k])) for k in ("T_minus", "T_plus")]
    points = []
    for i in range(1, 111):
        a = curve.arc(left+(right-left)*i/111)
        points.append({k:a[k].pair() for k in ("g", "T", "P", "Q")})
    for kind in ("P", "Q"):
        points.append({k:stage[kind][k] for k in ("g", "T", "P", "Q")})
    for t, g in ((left, "g_upper"), (right, "g_lower")):
        points.append(dict(T=t.pair(), g=region[g], P=["0", "0"], Q=["0", "0"]))
    points.sort(key=lambda x:avg(x["g"]))
    demand(all(avg(a["g"]) < avg(b["g"]) and avg(a["T"]) > avg(b["T"])
               for a, b in zip(points, points[1:])), "ordered coexistence branch")
    for k in ("P", "Q"):
        demand(max(avg(s[k]) for s in points) == avg(stage[k][k]), "interior maximum")

    light = folder/"worker/40005-P/light12-40005-P.json"
    files.append(light)
    worker = json.loads(light.read_bytes())
    demand(worker["passed"] and worker["J"] == -.2 and worker["omega"] == 1, "worker status")
    demand(all(sha(ROOT/p) == v for p, v in worker["hashes"].items()), "worker provenance")
    r, = worker["rows"]
    demand(r["delta"] == label and r["station"] == "P" and r["N"] == 12, "worker coordinates")
    demand(worker["columns"] == ["Y", "Z", "U", "Y_free", "U_free"], "worker columns")
    sweeps = []
    for w in r["fine"]["windows"]:
        y, _, u, ys, us = w["delta"][0]
        sweeps.append([w["h"], y/r["P"], u/r["Q"], ys/r["P"], us/r["Q"]])
    match = [r["fine"]["false_match_h"][i] for i in (0, 2)]
    for j in range(1, 5):
        demand(all(a[j] > b[j] > 0 for a, b in zip(sweeps, sweeps[1:])), "smooth contrast")
        demand(sweeps[0][j] > 1 > sweeps[-1][j], "contrast scale")
    for j, x in enumerate(match, 1):
        demand(any(a[0] >= x >= b[0] and a[j] >= 1 >= b[j]
                   for a, b in zip(sweeps, sweeps[1:])), "matched half-window")
    demand(first["T"] == better["T"] == "0.125", "isotherm mismatch")
    table = {k["delta"]:k["ratio_to_first"] for k in first["cases"]}
    for k in better["cases"]:
        for name in ("P", "Q"):
            old, new = [list(map(float, v[name])) for v in (table[k["delta"]], k["ratio_to_40005"])]
            demand(max(old[0], new[0]) <= min(old[1], new[1]), "disjoint ratio checks")
        table[k["delta"]] = k["ratio_to_40005"]
    table[label] = {key:["1", "1"] for key in ("P", "Q")}
    slices = [{key:table[x][key] for key in ("P", "Q")} | {"delta":x}
              for x in sorted(table, key=float, reverse=True)]
    demand(len(slices) == 6 and all(avg(b[k]) > avg(a[k]) for k in ("P", "Q")
                   for a, b in zip(slices, slices[1:])), "isotherm signal")
    settings = sorted(bounds["cases"], key=lambda z:(-float(z["delta"]), z["tag"]))
    sizes = []
    for v in settings:
        n5, n2 = [v["targets"][key]["N"] for key in (".05", ".02")]
        demand(0 < n5 < n2 and all(float(side[1]) <= .25 for target in v["targets"].values()
                                  for side in target["single_miss"].values()), "median certificate")
        sizes.append([v["delta"], v["tag"], n5, n2])
    demand(len(sizes) == 6 and [z[1] for z in sizes] == ["P", "Q"]*2+["fixed_T"]*2, "stations")
    return dict(curve=points, stations={k:stage[k] for k in ("P", "Q")},
                ppm=avg(stage["metrics"]["g_ppm"]), sweeps=sweeps, match=match,
                station12={k:r[k] for k in ("g", "T", "P", "Q")}, ratios=slices, sizes=sizes), files


def size_label(n):
    """Round upward to three significant digits for sufficient system sizes."""
    exponent = len(str(n))-1
    step = 10**(exponent-2)
    digits = (n+step-1)//step
    if digits >= 1000:
        digits, exponent = 100, exponent+1
    return r"$%.2f\times10^{%d}$"%(digits/100, exponent)


def figure(data):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager, ticker
    from matplotlib.lines import Line2D
    import numpy as np

    fonts = ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei")
    available = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in fonts if f in available)
    ink, muted, rule = "#12364B", "#506B78", "#D8E4E9"
    blue, orange, teal, plum = "#116D9D", "#C95026", "#037B70", "#74509A"
    mpl.rcParams.update({"font.family":[font, "DejaVu Sans"], "mathtext.fontset":"dejavusans",
        "font.size":11.5, "text.color":ink, "axes.labelcolor":ink, "xtick.color":muted,
        "ytick.color":muted, "axes.edgecolor":"#B7CAD3", "axes.unicode_minus":False,
        "axes.labelpad":7, "xtick.major.pad":5, "ytick.major.pad":5,
        "lines.solid_capstyle":"round", "axes.spines.right":False, "axes.spines.top":False})
    fig = plt.figure(figsize=(16, 11.65), facecolor="white")
    def line(x0, x1, y):
        fig.add_artist(Line2D((x0, x1), (y, y), transform=fig.transFigure, color=rule, lw=1.0))
    def header(x, y, code, title, subtitle):
        fig.text(x, y, code, color=teal, fontsize=17, weight="bold", va="baseline")
        fig.text(x+.025, y, title, fontsize=15.4, weight="bold", va="baseline")
        fig.text(x, y-.028, subtitle, fontsize=11, color=muted, va="baseline")

    fig.text(.045, .948, "降低纵场后，怎样分辨光子跳幅与潜热？", fontsize=23, weight="bold")
    fig.text(.046, .915, r"一维量子 Dicke–Ising 链的平衡态   /   $J=-0.2$，$\hbar=k_{\rm B}=\omega=1$",
             fontsize=11.5, color=muted)
    fig.text(.657, .950, r"$P$   相干光子密度跳幅", color=blue, weight="bold", fontsize=13)
    fig.text(.863, .950, r"$Q$   每站潜热", color=orange, weight="bold", fontsize=13)
    fig.text(.657, .915, "两种热力学量都取自升温进入超辐射相的一级边界", color=muted, fontsize=10.7)
    line(.045, .964, .895)
    header(.045, .857, "A", "同一共存线上的两个峰相互分离",
           r"$\Delta=0.40005$，各曲线按自身峰值归一。两峰相对间距取 $(g_P-g_Q)/g_P$。")
    header(.531, .857, "B", "缩小温窗后，小环的读数差趋于零",
           r"同一纵场，$N=12$，固定在 $P$ 峰附近。空心点已扣除自由振子贡献。")
    header(.045, .432, "C", "固定温度下，光子跳幅和潜热随纵场降低而增大",
           r"$T=0.125$，逐点取共存值，以 $\Delta=0.40005$ 为基准。")
    header(.531, .432, "D", "用两侧读数的中位数估计光子跳幅",
           "相界两侧各取 101 次独立读数，比较两种相对误差下的充分规模。")
    a, b, c, d = [fig.add_axes([x, y, w, .251]) for x, y, w in (
        (.088, .548, .379), (.576, .548, .382), (.088, .125, .379), (.625, .125, .333))]
    for ax in (a, b, c, d):
        ax.set_axisbelow(True)
        ax.grid(axis="x" if ax is d else "y", color="#DFE9EE", lw=.9)
        ax.tick_params(length=3, labelsize=10.2)
    shared = data["stations"]
    project = lambda p: (avg(p["g"])-.5477)*1e6
    x = [project(p) for p in data["curve"]]
    for key, color, ls, shape in (("P", blue, "-", "o"), ("Q", orange, "--", "D")):
        pos = project(shared[key])
        scaled = [avg(r[key])/avg(shared[key][key]) for r in data["curve"]]
        a.plot(x, scaled, color=color, ls=ls, lw=2.6, label=key)
        a.vlines(pos, 0, 1.08, lw=1.1, ls=":", color=color, alpha=.75)
        a.scatter(pos, 1., s=67, marker=shape, color=color, edgecolors="white", linewidths=1.2, zorder=5)
    x0, x1 = [project(shared[k]) for k in ("Q", "P")]
    a.annotate("", xy=(x0, 1.084), xytext=(x1, 1.084),
               arrowprops=dict(arrowstyle="<->", shrinkA=0, shrinkB=0, color=ink, lw=1.1))
    a.text((x0+x1)/2, 1.109, "%.2f ppm"%data["ppm"], ha="center", va="bottom", fontsize=10.4)
    a.set(xlim=(-58, 34), ylim=(0, 1.19), ylabel="相对峰值",
          xlabel=r"入口耦合偏移    $(g-0.5477)\times 10^6$")
    a.set_xticks(range(-50, 31, 10))
    a.legend(loc="lower center", ncol=2, framealpha=1, edgecolor="none", fontsize=11, handlelength=2.4)

    h, y, u, yc, uc = np.array(data["sweeps"]).T
    for raw, removed, color, marker in ((y, yc, blue, "o"), (u, uc, orange, "D")):
        b.plot(h, raw, color=color, lw=2.25)
        b.scatter(h, removed, marker=marker, edgecolors=color, linewidths=1.35, s=28,
                  facecolors="white", zorder=4)
    b.set(xscale="log", yscale="log", xlim=(8e-4, 5.8e-8), ylim=(2.3e-4, 900),
          ylabel="两端差与热力学量级之比", xlabel=r"温度半窗 $h_T$    （向右缩小）")
    b.set_yticks([.001, .01, .1, 1, 10, 100])
    b.set_xticks([1e-4, 1e-5, 1e-6, 1e-7])
    b.xaxis.set_minor_locator(ticker.NullLocator())
    b.yaxis.set_minor_locator(ticker.NullLocator())
    b.axhline(1, color=muted, ls=(0,(4,3)), lw=1.15)
    for idx, color in enumerate((blue, orange)):
        h0 = data["match"][idx]
        b.scatter(h0, 1, edgecolors="white", linewidths=1, s=59, color=color, zorder=6)
        exp = math.floor(math.log10(h0))
        b.text(h0, 3.1, r"$%.2f\times10^{%d}$"%(h0/10**exp, exp), ha="center",
               color=color, fontsize=10.5, weight="bold")
    b.text(2.6e-5, 41, r"每站内能差 / $Q$", color=orange, weight="bold", fontsize=11.5)
    b.text(1.7e-5, .0037, r"光子密度差 / $P$", color=blue, weight="bold", fontsize=11.5)
    b.text(1.5e-6, 150, "两条实线达到 1 时", fontsize=10.5, color=muted)
    b.text(1.5e-6, 40, "半窗相差约 %.0f 倍"%(data["match"][0]/data["match"][1]),
           fontsize=12.5, color=ink, weight="bold")

    slices = data["ratios"]
    xpos = np.arange(len(slices))
    for k, color, step in (("P", blue, -.205), ("Q", orange, .205)):
        vals = np.array([avg(v[k]) for v in slices])
        err = np.array([float(v[k][1])-float(v[k][0]) for v in slices])/2
        c.bar(xpos+step, vals, .365, color=color, label=k, zorder=2)
        c.errorbar(xpos+step, vals, yerr=err, fmt="none", ecolor=ink, elinewidth=1,
                   capsize=3, capthick=.85, zorder=3)
        for x, value in zip(xpos+step, vals):
            c.text(x, value+.23, "%.2f"%value, ha="center", color=color, weight="bold", fontsize=9.7)
    c.set_xticks(xpos, [z["delta"].ljust(6,"0") for z in slices])
    c.set(xlim=(-.56, len(xpos)-.44), ylim=(0, 9.8), ylabel="相对基准的倍数",
          xlabel=r"纵场  $\Delta$    （向右减小）")
    c.set_yticks(range(0, 10, 2))
    c.legend(loc="upper left", frameon=False, ncol=2, handlelength=1.25)
    c.text(-.38, 7.03, "柱高取区间中点，短横线表示上下界", fontsize=10.4, color=muted)

    ylocs = [5.2, 4.2, 3.2, 2.2, .9, -.1]
    d.set(xscale="log", xlim=(6e10, 2e17), ylim=(-.64, 6.46), xlabel=r"充分条件给出的自旋数  $N$")
    d.set_xticks([10.**i for i in range(12, 17)])
    d.xaxis.set_minor_locator(ticker.NullLocator())
    d.set_yticks(ylocs, [x+"   "+("定温" if tag == "fixed_T" else tag+" 峰")
                        for x, tag, _, _ in data["sizes"]])
    d.spines["left"].set_visible(False)
    d.tick_params(axis="y", length=0, pad=10, labelsize=10.2)
    d.text(-.025, .945, r"纵场 $\Delta$   设置", transform=d.transAxes, ha="right", va="center",
           color=muted, fontsize=10.4)
    d.axhline(1.56, color=rule, lw=1.1)
    for i, ((_, _, n5, n2), loc) in enumerate(zip(data["sizes"], ylocs)):
        d.plot([n5, n2], [loc, loc], color="#A5BCC9", lw=2.25)
        for x, col, sym, offset, align, key in ((n5, teal, "o", -8, "right", "5%"),
                                                (n2, plum, "D", 8, "left", "2%")):
            d.scatter(x, loc, color=col, marker=sym, s=55, linewidth=1, edgecolor="white",
                      label=key if i == 0 else None, zorder=4)
            d.annotate(size_label(x), xy=(x, loc), xytext=(offset, 0), textcoords="offset points",
                       va="center", ha=align, color=col, fontsize=10.1)
    d.legend(loc="upper left", frameon=False, ncol=2, handletextpad=.25, borderaxespad=0,
             columnspacing=1.3, fontsize=10.7)
    d.text(.975, .945, r"定温组  $T=0.125$", transform=d.transAxes, ha="right", va="center",
           color=muted, fontsize=10.4)
    line(.045, .964, .055)
    fig.text(.045, .022, "B 固定耦合，比较中心温度两侧的读数。平滑热背景也能达到目标量级。", color=muted, fontsize=10.6)
    fig.text(.531, .022, "D 取两侧位移平方的中位数之差。充分规模向上取三位有效数字。", color=muted, fontsize=10.6)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for text in fig.texts:
        rect = text.get_window_extent(renderer)
        demand(rect.xmin >= 0 and rect.ymin >= 0 and rect.xmax <= fig.bbox.width and
               rect.ymax <= fig.bbox.height, "figure text outside canvas")
    return fig, font, mpl.__version__


def draw(folder, path):
    data, files = collect(folder)
    fig, font, version = figure(data)
    from matplotlib import pyplot as plt
    fig.savefig(path, facecolor="white", dpi=155)
    plt.close(fig)
    modules = (*CODE, "deep_plot")
    return dict(**provenance(modules, files), passed=True, font=font, matplotlib=version,
                data=data, image=path.name, sha256=sha(path), dpi=155,
                columns=dict(sweeps=["T half-window", "dY/P", "dU/Q", "dY_free/P", "dU_free/Q"],
                             sizes=["delta", "station", "N_5pct", "N_2pct"]),
                scope="Coexistence arc vs N=12 Gibbs contrasts; isothermal ratios and sufficient sizes.",
                command="python code/src/ft_tc_deep_plot.py --input <run> --output <run>/plot.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    png = args.output.with_suffix(".png")
    if png.exists() or args.output.exists():
        raise FileExistsError(args.output)
    png.parent.mkdir(parents=True, exist_ok=True)
    write(args.output, draw(args.input.resolve(), png))
