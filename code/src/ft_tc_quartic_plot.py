"""Illustrate the local a4 diagnostic, without interpolating a phase boundary."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    data = json.loads(args.input.read_bytes())
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)
    def tr(cn, en):
        return cn if font else en
    ink, blue, red, gray = "#15354b", "#116ca3", "#c4542c", "#52697b"
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#aac0cd", "axes.labelcolor": ink, "text.color": ink,
                         "xtick.color": gray, "ytick.color": gray, "axes.unicode_minus": False,
                         "font.size": 11})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6))
    fig.subplots_adjust(left=.073, right=.978, top=.80, bottom=.20, wspace=.26)
    p = [z for z in data["profile"] if .14 <= z["delta"] <= .32]
    x = np.array([z["delta"] for z in p])
    t = data["model"]["profile_T"]
    z = next(z for z in data["fold"] if z["T"] == t)
    a.set_title(tr("固定温度下，四阶系数两次变号", "Two sign changes at fixed temperature"),
                loc="left", fontsize=14, pad=26, weight="bold")
    a.text(0, 1.035, f"$T={t}$     "+tr("阴影标出两个零点之间的区间","Shading lies between the two roots"),
           transform=a.transAxes, color=gray, fontsize=10)
    a.axvspan(z["left"], z["right"], color="#f9eadb", zorder=0)
    for key, k, color, style, label in [
            ("core", 1, blue, "-", tr("同点与最近邻", "On-site + bond")+"  $C$"),
            ("tail", -1, red, "--", tr("更远关联的幅值", "Beyond bonds")+"  $|R|$")]:
        a.plot(x, [k*1e3*r[key] for r in p], color=color, lw=2.3, ls=style, label=label)
    a.text((z["left"]+z["right"])/2, 6.1, r"$a_4<0$", ha="center", color=red, fontsize=13)
    a.set(xlim=(.14,.32), ylim=(4,21.5), xticks=[.15,.2,.25,.30],
          ylabel=tr("四阶贡献", "Quartic terms")+r"  $(\times 10^{-3})$")
    a.legend(loc="upper right", frameon=False, fontsize=10)
    top = data["peak_checks"][-1]
    rows = sorted(data["slopes"][:4]+[top], key=lambda p:p["delta"])
    b.set_title(tr("上支斜率在峰顶变号", "The upper-root slope reverses"),
                loc="left", fontsize=14, pad=26, weight="bold")
    b.text(0, 1.035, tr("每组取该纵场对应的上支温度", "Each group evaluated at its own upper root"),
           transform=b.transAxes, color=gray, fontsize=10)
    x = np.arange(len(rows))
    b.axhline(0, color="#94a8b3", lw=.95)
    b.bar(x-.17, [r["slope_core"] for r in rows], width=.31, color=blue, label=tr("同点与最近邻","On-site + bond"))
    b.bar(x+.17, [r["slope_tail"] for r in rows], width=.31, color=red, label=tr("更远关联","Beyond bonds"))
    b.scatter(x, [r["slope_a4"] for r in rows], s=47, marker="D", edgecolor="white",
              color=ink, label=tr("合计","Total"), zorder=3)
    b.set(xticks=x, xticklabels=["0.15","0.20",tr("峰顶","Peak")+"\n0.213","0.25","0.30"],
          ylim=(-.37,.45), ylabel=r"$dT_{\rm upper}/d\Delta$")
    b.legend(loc="upper center", frameon=False, ncol=3, fontsize=9, columnspacing=1.25)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e5ebef", lw=.8)
        ax.set_xlabel(tr("纵场", "Longitudinal field")+r"  $\Delta$")
    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    fig.savefig(args.output, dpi=156, metadata={"Source":sha(Path(__file__)), "Input":sha(args.input)})
    plt.close(fig)


if __name__ == "__main__":
    main()
