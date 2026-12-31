"""Test a straight width law and compare fixed-field jumps with sixth order."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import MaxNLocator


def draw(data, output, metadata):
    samples = sorted(data["intervals"], key=lambda row: row["T"])
    matched = sorted(data["matched"], key=lambda row: row["T"])
    first = [r for r in matched if r["order"] == "first" and r.get("jump") is not None]
    paired = [r for r in first if r.get("local6") is not None and r["local6"] > 0]
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)

    def tr(zh, en):
        return zh if font else en

    ink, gray, blue, teal, red = "#15344a", "#486374", "#495e97", "#076d80", "#b44c22"
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#bacbd3", "axes.labelcolor": ink, "text.color": ink,
                         "xtick.color": gray, "ytick.color": gray, "axes.unicode_minus": False,
                         "font.size": 11})
    fig = plt.figure(figsize=(13, 6.15))
    grid = fig.add_gridspec(2, 2, left=.077, right=.97, bottom=.20, top=.78,
                            width_ratios=[1.12, 1], height_ratios=[2.15, 1], wspace=.275, hspace=.19)
    w = fig.add_subplot(grid[:, 0])
    j = fig.add_subplot(grid[0, 1])
    err = fig.add_subplot(grid[1, 1], sharex=j)
    for ax in (w, j, err):
        ax.set_axisbelow(True)
        ax.grid(color="#e1e9ed", lw=.8)
        ax.tick_params(length=0, pad=6)
    for ax, title in ((w, tr("一级区间宽度的直线检验", "Straight-line test for interval widths")),
                      (j, tr("腔位移跳幅", "Displacement jumps") + r"   $\Delta=0.213$")):
        fig.text(ax.get_position().x0, .912, title, weight="bold", fontsize=15)
    for ax in (w, err):
        ax.set_xlabel(tr("温度", "Temperature") + r"  $T$")
    w.set(ylabel=tr("宽度", "Width") + r"  $W$", xticks=[s["T"] for s in samples])
    w.tick_params(axis="x", labelsize=9.5)
    bounds = {}
    for s in samples:
        t, (lo, hi) = s["T"], s.get("width") or (None, None)
        if lo is not None and hi is not None:
            bounds[t] = lo, hi
            w.plot([t, t], [lo, hi], "_-", color=blue, ms=11, mew=1.8, lw=2.4)
        else:
            w.axvline(t, ls=":", color=gray)
            w.text(t, .04, tr("未夹定", "Open"), transform=w.get_xaxis_transform(),
                   ha="center", va="bottom", color=gray, fontsize=9)
        if s.get("core_lower") is not None:
            w.plot(t, s["core_lower"], "^", color=teal, ms=8, mec="white", zorder=4)
    w.set_ylim(bottom=0)
    w.margins(x=.085)
    handles = [
        w.errorbar([], [], yerr=[], fmt="none", lw=2.4, color=blue, label=tr("全场采样范围", "Sample brackets")),
        plt.Line2D([], [], marker="^", ms=7, ls="", color=teal,
                   label=tr(r"由 $a_4<0$ 得到的下界", r"Bound from $a_4<0$"))]
    # Use only the preselected sampled brackets. Never move an unresolved endpoint.
    ta, tm, tb = .247, .253, .257
    if all(t in bounds for t in (ta, tm, tb)):
        ua, ub, lm = bounds[ta][1], bounds[tb][1], bounds[tm][0]
        chord = ua + (ub-ua)*(tm-ta)/(tb-ta)
        line, = w.plot([ta, tb], [ua, ub], "--", color=red, lw=1.7, zorder=1.8,
                       label=tr("两端上限连线", "Upper chord"))
        handles.append(line)
        w.plot(tm, chord, "o", ms=5, mec="white", color=red, zorder=3)
        w.annotate(rf"$T={tm:.3f}$" + "\n" +
                   tr("采样下限", "Sample lower") + rf"  $L={lm:.4f}$" + "\n" +
                   tr("上限弦线", "Upper chord") + rf"  $C={chord:.4f}$" + "\n" +
                   rf"$L-C={lm-chord:+.4f}$", xy=(tm, chord), xytext=(.055, .105),
                   textcoords="axes fraction", fontsize=10, linespacing=1.55,
                   bbox=dict(boxstyle="round,pad=.6", fc="#f1f6fa", ec="none"),
                   arrowprops=dict(arrowstyle="-", color=gray, lw=.9, shrinkA=7, shrinkB=5))
    w.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.02, 1, .1), mode="expand",
             ncol=len(handles), frameon=False, borderaxespad=0, handletextpad=.4, fontsize=10)

    # Only finite jumps have a location on either vertical axis.
    ts = [r["T"] for r in first]
    j.plot(ts, [r["jump"] for r in first], "o", mfc="white", mec=blue, mew=1.7, ms=9,
           label=tr("全场跳幅", "Full-field jump") + r"  $j$")
    tp = [r["T"] for r in paired]
    j.plot(tp, [r["local6"] for r in paired], "d", color=red, ms=5,
           label=tr("六阶预测", "Sixth order") + r"  $j_6$")
    j.set_ylabel(tr("跳幅", "Jump") + r"  $j$")
    j.tick_params(labelbottom=False)
    if first:
        j.set_ylim(0, 1.1*max(max(r["jump"], r.get("local6") or 0) for r in first))
    j.yaxis.set_major_locator(MaxNLocator(4))
    j.legend(loc="lower left", bbox_to_anchor=(0, 1.03), ncol=2, frameon=False, borderaxespad=0,
             handletextpad=.4, fontsize=10)
    rel = [100*(r["jump"]/r["local6"]-1) for r in paired]
    err.axhline(0, lw=.85, color=gray)
    err.vlines(tp, 0, rel, color=teal, lw=2)
    err.plot(tp, rel, "o", color=teal, ms=5)
    err.set_ylabel(r"$100(j/j_6-1)$" + "\n" + r"$(\%)$", fontsize=10)
    err.yaxis.set_major_locator(MaxNLocator(3))
    err.margins(y=.14)
    if len(ts) > 1 and ts[-1] - ts[-2] < .0005:
        j.annotate(rf"$T={ts[-1]:.4f}$", (ts[-1], first[-1]["jump"]), xytext=(-14, -10),
                   ha="right", va="top", textcoords="offset points", fontsize=9, color=gray,
                   arrowprops=dict(arrowstyle="-", color=gray, lw=.8, shrinkB=6))
    for n, r in enumerate(r for r in reversed(matched) if r not in first):
        label = {"first": tr("跳幅缺失", "Jump missing"),
                 "continuous": tr("连续候选", "Continuous candidate"),
                 "unresolved": tr("未分辨", "Unresolved")}[r["order"]]
        for ax in (j, err):
            ax.axvline(r["T"], ls=":", color=teal, lw=1.5)
        j.annotate(label + "\n" + rf"$T={r['T']:.4f}$", (r["T"], .93-.21*(n % 3)), xycoords=("data", "axes fraction"),
                   xytext=(-7, 0), textcoords="offset points", ha="right", va="top", linespacing=1.45,
                   fontsize=10, color=teal, bbox=dict(fc="white", ec="none", pad=1.0))
    err.set_xticks(sorted({round(r["T"], 3) for r in matched if r["T"] == round(r["T"], 3)}))
    err.margins(x=.075)
    fig.text(.035, .045, tr(r"仅考察包含 $\Delta=0.213$ 的一级分支。采样上限依赖两侧的连续起始判定。右图仅对已分辨的一级样本计算跳幅。",
                            r"Widths refer to the first-order branch containing $\Delta=0.213$. Upper limits require continuous onset on both sides. Only resolved jumps are shown."),
             color=gray, fontsize=10)
    with output.open("xb") as stream:
        fig.savefig(stream, format="png", dpi=148, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    draw(json.loads(raw), args.output, {"Input": hashlib.sha256(raw).hexdigest(),
                                       "Source": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
