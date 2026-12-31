"""Compare sampled transition orders and candidate interval widths at fixed T."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch


def draw(data, output, metadata):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)

    def tr(zh, en):
        return zh if font else en

    ink, band, bar = "#15344a", "#e0d6b2", "#495e97"
    styles = {"continuous": ("o", "#076d8b", tr("连续", "Continuous")),
              "first": ("D", "#b44c22", tr("一级", "First order")),
              "unresolved": ("x", "#53626b", tr("未判定", "Unresolved"))}
    rows = data["rows"]
    intervals = {i["T"]: i for i in data["intervals"]}
    if not intervals or set(intervals) != {r["T"] for r in rows} or len(intervals) != len(data["intervals"]):
        raise ValueError("Expected one interval record per temperature")
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"] if font else ["DejaVu Sans"],
                         "text.color": ink, "xtick.color": ink, "ytick.color": ink,
                         "font.size": 11, "axes.edgecolor": "#c3d0d7"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.2), width_ratios=[2, 1], sharey=True)
    fig.subplots_adjust(left=.098, right=.975, top=.70, bottom=.22, wspace=.12)
    fig.text(.035, .90, tr("定温扫描中的超辐射相变阶数", "Order of superradiant onset at fixed temperature"),
             fontsize=16, weight="bold")
    left.set_title(tr("各采样点的相变阶数", "Sampled transition orders") + r"  ($\Delta$)", loc="left", color=ink)
    right.set_title(tr("候选一级区间的宽度", "Candidate first-order width") + r"  ($\Delta_R-\Delta_L$)",
                    loc="left", color=ink)
    for ax in (left, right):
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e3ecf1")
    left.margins(x=.055)
    right.set_xlim(0, max(i["width"][1] for i in intervals.values()) * 1.18)
    temps = sorted(intervals, reverse=True)
    left.set_yticks(range(len(temps)), [rf"$T={t:g}$" for t in temps])
    left.set_ylim(-.52, len(temps) - .55)
    for y, t in enumerate(temps):
        points = sorted((r["delta"], r["order"]) for r in rows if r["T"] == t)
        for j, (x, order) in enumerate(points):
            # Stagger adjacent symbols only vertically to preserve exact delta.
            dy = .16 if j + 1 < len(points) and points[j + 1][0] - x < .004 else 0
            marker, color, _ = styles[order]
            left.plot(x, y + dy, marker, color=color, ms=7, zorder=3)
        for key in ("left", "right", "width"):
            lo, hi = intervals[t][key]
            if not 0 <= lo <= hi:
                raise ValueError(f"Invalid {key} bracket at T={t}")
            if key == "width":
                right.plot([lo, hi], [y, y], "|-", color=bar, lw=4, ms=13, mew=2)
            else:
                left.fill_between([lo, hi], y - .105, y + .105, color=band)
            ax = right if key == "width" else left
            ax.text((lo + hi) / 2, y - .19, f"{lo:.3f} – {hi:.3f}", ha="center", va="top", fontsize=10)
    handles = [plt.Line2D([], [], ls="", marker=m, color=c, label=label)
               for key, (m, c, label) in styles.items() if any(r["order"] == key for r in rows)]
    handles.append(Patch(color=band, label=tr("候选变阶区间", "Order-change brackets")))
    fig.legend(handles=handles, frameon=False, ncol=len(handles), fontsize=10,
               loc="upper right", bbox_to_anchor=(.98, .98), columnspacing=1.1, handletextpad=.4)
    fig.text(.035, .048, tr("每点独立扫描耦合 g，邻近符号仅纵向错开。宽度假定两次变阶之间只有一个连通的一级区间，所示范围仅反映采样间隔。",
                            "Each point scans g independently. Widths assume a single first-order interval. Brackets reflect sampling only."),
             color="#465e6c", fontsize=10)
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
