"""Compare full-field order brackets with zero-field predictions at fixed T."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch


def draw(data, output, metadata):
    rows, intervals, peak = data["rows"], data["intervals"], data["peak"]
    tp, dp, kappa = peak["T"], peak["delta"], peak["curvature_half"]
    temps = sorted(i["T"] for i in intervals)
    if len(temps) != len(set(temps)) or set(temps) != {r["T"] for r in rows}:
        raise ValueError("Expected one interval record per sampled temperature")
    if not (kappa > 0 and tp > max(temps)):
        raise ValueError("Expected a positive curvature magnitude and samples below the peak")

    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)

    def tr(zh, en):
        return zh if font else en

    ink, gray, band, bar, curve = "#15344a", "#486374", "#e6d6a1", "#495e97", "#aa5522"
    styles = {"continuous": ("o", "#076d8b", tr("连续", "Continuous")),
              "first": ("d", "#b44c22", tr("一级", "First order")),
              "unresolved": ("x", gray, tr("未判定", "Unresolved"))}
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#bacbd3", "axes.labelcolor": ink,
                         "text.color": ink, "xtick.color": gray, "ytick.color": gray, "font.size": 11})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.8, 5.8), width_ratios=[1.15, 1])
    fig.subplots_adjust(left=.08, right=.978, top=.765, bottom=.22, wspace=.245)
    fig.text(.035, .916, tr("超辐射一级区间的定温扫描与零场预测",
                           "First-order superradiant onset and zero-field predictions"),
             fontsize=16, weight="bold")
    fig.text(.978, .916, rf"$T_p={tp:.6f},\quad \Delta_p={dp:.6f},\quad \kappa={kappa:.5f}$",
             fontsize=12, ha="right")
    left.set(xlabel=tr("纵场", "Longitudinal field") + r"  $\Delta$",
             ylabel=tr("温度", "Temperature") + r"  $T$", yticks=temps)
    right.set(xlabel=tr("距峰顶的温差", "Distance below peak") + r"  $10^3(T_p-T)$",
              ylabel=tr("宽度", "Width") + r"  $W=\Delta_R-\Delta_L$")
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(color="#e1e9ed", lw=.8)
        ax.tick_params(length=0, pad=6)
    for row in rows:
        marker, color, _ = styles[row["order"]]
        # Keep even the pair spaced by 0.002 at the true (delta, T) coordinates.
        size, edge = (4.5, 0) if marker == "d" else (5.5, .75)
        left.plot(row["delta"], row["T"], marker, color=color, ms=size, mew=edge, zorder=4)
    left.plot(dp, tp, "*", color=ink, ms=10)
    left.annotate(tr("零场峰顶", "Zero-field peak"), (dp, tp), xytext=(8, 0),
                  textcoords="offset points", va="center", fontsize=9)
    left.margins(x=.055, y=.095)
    for i in intervals:
        t, pred = i["T"], i["zero_field"]
        for side in ("left", "right"):
            lo, hi = i[side]
            left.plot([lo, hi], [t, t], color=band, lw=9, solid_capstyle="butt", zorder=2)
            left.plot(pred[side], t, "|", color=ink, ms=14, mew=1.8, zorder=3)
        x, (lo, hi) = 1000*(tp-t), i["width"]
        right.plot([x, x], [lo, hi], "_-", color=bar, ms=10, mew=1.6, lw=2.6)
        right.plot(x, pred["width"], "o", color=ink, mec="white", ms=7, zorder=4)
        right.annotate(rf"$T={t:.3f}$", (x, hi), xytext=(0, 6), textcoords="offset points",
                       ha="center", va="bottom", color=bar, fontsize=9)
    # Sample uniformly in sqrt(Tp - T) for a smooth tangent at the origin.
    dt = [(tp-min(temps))*(n/200)**2 for n in range(201)]
    right.plot([1000*d for d in dt], [2*math.sqrt(d/kappa) for d in dt],
               "--", lw=1.7, color=curve, zorder=1.8)
    ymax = max(max(i["width"][1], i["zero_field"]["width"], i["zero_field"]["quadratic_width"])
               for i in intervals)
    right.set(xlim=(0, 1.12*max(dt)*1000), ylim=(0, 1.16*ymax))
    marks = [plt.Line2D([], [], ls="", marker=m, color=c, label=label)
             for key, (m, c, label) in styles.items() if any(r["order"] == key for r in rows)]
    marks += [Patch(color=band, label=tr("变阶范围", "Brackets")),
              plt.Line2D([], [], ls="", marker="|", ms=13, mew=1.8, color=ink,
                         label=tr("零场", "Zero field") + r" $a_4=0$")]
    widths = [right.errorbar([], [], yerr=[], fmt="none", capsize=4, lw=2.5, color=bar,
                             label=tr("全场夹定范围", "Full-field brackets")),
              plt.Line2D([], [], ls="", marker="o", color=ink, label=tr("零场两根之差", "Root spacing")),
              plt.Line2D([], [], ls="--", color=curve, label=r"$2\sqrt{(T_p-T)/\kappa}$")]
    for ax, handles in ((left, marks), (right, widths)):
        ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.04, 1, .1), mode="expand",
                  frameon=False, ncol=len(handles), borderaxespad=0, handletextpad=.4, fontsize=10)
    fig.text(.035, .042, tr("各点独立扫描耦合 g。宽度假定一级区间连通，夹定范围仅反映采样间隔。虚线源自零场峰顶的二次展开，未拟合全场数据。",
                            "Separate g scans. Widths assume one interval. Brackets reflect sampling only. The dashed prediction uses zero-field curvature only."),
             fontsize=10, color=gray)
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
