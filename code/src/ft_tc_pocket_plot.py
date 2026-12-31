"""Show the certified low-temperature signs at fixed longitudinal fields."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Patch


def segments(row):
    """Leave each root enclosure out of both adjacent sign intervals."""
    start, end = map(float, row["span"])
    sign = row["left"]
    for root in row["roots"]:
        lo, hi = map(float, root["bracket"])
        if not start <= lo <= hi <= end or root["orientation"] != -sign:
            raise ValueError("Inconsistent root enclosures")
        yield start, lo, sign
        start, sign = hi, root["orientation"]
    if sign != row["right"]:
        raise ValueError("Wrong sign at upper endpoint")
    yield start, end, sign


def draw(data, output, metadata):
    lines = sorted(data["pocket"], key=lambda r: float(r["delta"]))
    if not all(r["variable"] == "T" and tuple(map(float, r["span"])) == (.1, .14) for r in lines):
        raise ValueError("Expected temperature scans on [0.10, 0.14]")
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)

    def tr(zh, en):
        return zh if font else en

    ink, gray = "#15344a", "#486374"
    colors = {1: "#97c7d8", -1: "#b84a21"}
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.edgecolor": "#bacbd3", "axes.labelcolor": ink,
                         "text.color": ink, "xtick.color": gray, "ytick.color": ink, "font.size": 11})
    fig, (full, zoom, table) = plt.subplots(1, 3, sharey=True, figsize=(13.4, 6.15),
                                          width_ratios=[2.3, 1.22, .75])
    fig.subplots_adjust(left=.142, right=.98, top=.785, bottom=.215, wspace=.16)
    fig.text(.033, .915, tr("低温下四阶系数的符号与负值区间宽度",
                           "Low-temperature signs and widths of the negative quartic region"),
             fontsize=16, weight="bold")
    fig.legend(handles=[Patch(color=colors[1], label=r"$a_4>0$"),
                        Patch(color=colors[-1], label=r"$a_4<0$")],
               loc="upper right", bbox_to_anchor=(.978, .967), ncol=2, frameon=False)
    full.set_yticks(range(len(lines)), [f"{float(r['delta']):.9f}".rstrip("0") for r in lines])
    full.set_ylim(len(lines)-.53, -.61)
    full.set_ylabel(tr("纵场", "Longitudinal field") + r"  $\Delta$")
    full.set(xlim=(.1, .14), xticks=[.1, .11, .12, .13, .14])
    zoom.set(xlim=(.1254, .1258), xticks=[.1254, .1256, .1258])
    table.axis("off")
    for ax, title in [(full, tr("检验温区", "Tested range")),
                      (zoom, tr("切触附近的窄温区", "Near tangency")),
                      (table, tr("负值区间宽度", r"Width for $a_4<0$"))]:
        ax.set_title(title, weight="bold", color=ink, fontsize=12, pad=13)
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e5ecf0")
        ax.set_xlabel(tr("温度", "Temperature") + r"  $T$")

    for y, row in enumerate(lines):
        parts = list(segments(row))
        for ax in (full, zoom):
            a, b = ax.get_xlim()
            for lo, hi, sign in parts:
                if lo < b and hi > a:
                    ax.barh(y, min(hi, b)-max(lo, a), left=max(lo, a), height=.32, color=colors[sign])
        if "width" in row:
            lo, hi = map(float, row["width"])
            if f"{lo:.4e}" != f"{hi:.4e}":
                raise ValueError("Width enclosure too broad for this display precision")
            mantissa, exponent = f"{lo:.4e}".split("e")
            label = "$" + rf"{mantissa}\times 10^{{{int(exponent)}}}$"
            # Label roots in just one panel using the scale that separates them.
            ax, decimals = (zoom, 7) if hi < .0004 else (full, 6)
            for root in row["roots"]:
                x = sum(map(float, root["bracket"]))/2
                ax.text(x, y-.225, f"{x:.{decimals}f}", ha="center", va="bottom", color=ink, fontsize=9)
        elif all(s == 1 for _, _, s in parts):
            label = tr("无负值", "None")
        else:
            label = tr("未夹定", "Open")
        table.text(.5, y, label, ha="center", va="center", color=ink if "width" in row else gray)
    fig.text(.033, .047, tr(r"各行独立固定 $\Delta$。$a_4<0$ 保证随耦合 $g$ 增大时超辐射以一级相变起始，$a_4>0$ 仍需有限场检验。根位置与宽度取近似值。",
                            r"Each row fixes $\Delta$. Negative $a_4$ guarantees first-order onset as $g$ increases. Positive $a_4$ needs finite-field checks. Labels are rounded."),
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
