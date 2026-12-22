"""Show the resolved displacement probes for each g scan at fixed temperature."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from ft_tc_main_slice import sha256


def draw(rows, path, source):
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei") if f in fonts), None)
    def tr(zh, en):
        return zh if font else en
    ink, cold, hot, line = "#15344a", "#076d8b", "#b44c22", "#91a2ac"
    plt.rcParams.update({"font.family":[font,"DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.spines.right":False, "axes.spines.top":False,
                         "axes.edgecolor":"#c3d0d7", "axes.unicode_minus":False,
                         "text.color":ink, "axes.labelcolor":ink, "xtick.color":ink,
                         "ytick.color":ink, "font.size":11})
    fig, axes = plt.subplots(1,4,figsize=(12,4.2),sharey=True)
    fig.subplots_adjust(left=.07,right=.978,top=.68,bottom=.25,wspace=.15)
    fig.text(.07,.923,tr("定温扫描中的平衡腔位移", "Equilibrium displacement at fixed temperature"),
             fontsize=17,weight="bold")
    fig.text(.978,.923,r"$T=0.255,\quad J=-0.2,\quad\omega=1$",ha="right",fontsize=13)
    for ax,r in zip(axes,rows,strict=True):
        if r["order"] not in ("continuous","first"):
            raise ValueError("a point remains unresolved")
        first = r["order"] == "first"
        label = tr("一级","First order") if first else tr("连续","Continuous")
        color = hot if first else cold
        ax.set_title(rf"$\Delta={r['delta']:.2f}$"+"    "+label, fontsize=12, weight="bold",
                     color=color, pad=10)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e3ecf1", lw=.8)
        ax.axvline(0,color=line,ls=":",lw=1.2)
        probes = [p for p in r["probes"] if p["offset"]>0]
        scale = 1e-6 if not first or r["delta"] == .2 else 1e-8
        xmax = max(p["offset"] for p in probes)/scale
        if first:
            xmax *= 1.6
            jump = r["jump"]
            ax.plot([0,0],[0,jump],color=color,ls="--",lw=1.6)
            ax.scatter([0],[jump],s=54,facecolor="white",edgecolor=color,lw=1.8,zorder=5)
            ax.text(-.1*xmax, jump+.004, f"{jump:.5f}", ha="right", color=color, fontsize=10)
            ax.set_xticks([-xmax/1.6,0,xmax/1.6])
        else:
            g = r["g_local"]
            x = np.linspace(0,xmax,301)
            h = np.sqrt(x*scale/(16*g**3*r["a4"]))
            ax.plot(x,h/(4*g),color=cold,ls="--",lw=1.4)
            ax.set_xticks([-16,-4,0,4,16])
        positive = [p["offset"]/scale for p in probes]
        ax.scatter(positive,[p["phi"] for p in probes],s=39,color=color,zorder=4)
        ax.scatter([-x for x in positive]+[0],[0]*(len(probes)+1),s=33,color=ink,zorder=4)
        ax.set(xlim=(-1.13*xmax,1.13*xmax),ylim=(-.004,.076),yticks=[0,.02,.04,.06])
        exponent = 6 if scale == 1e-6 else 8
        ax.set_xlabel(r"$(g-g_c)\,/\,10^{-"+str(exponent)+r"}$")
        ax.text(.5,.9,rf"$g_c={r['center']:.7f}$",transform=ax.transAxes,ha="center",fontsize=10)
    axes[0].set_ylabel(r"$|\varphi_{\rm eq}|$")
    handles = [Line2D([],[],marker="o",ls="",color=ink,ms=6),
               Line2D([],[],ls="--",color=cold),Line2D([],[],ls="--",color=hot)]
    fig.legend(handles,[tr("正常态","Normal"),tr("连续起始的平方根近似","Square-root approximation"),
                        tr("共存时的位移跳跃","Displacement jump")],
               loc="upper left",bbox_to_anchor=(.061,.89),frameon=False,ncol=3,fontsize=10)
    fig.text(.07,.044,tr("各图以本截面的临界耦合为原点，横轴单位见各图。彩色实点为超辐射侧的非零平衡位移。",
                          "Offsets use the threshold and units of each panel. Colored dots show nonzero equilibria."),
             color="#465e6c",fontsize=10)
    fig.savefig(path,dpi=148,metadata={"Source":sha256(Path(__file__)),"Input":sha256(source)})
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    draw(json.loads(args.input.read_bytes())["rows"],args.output,args.input)
