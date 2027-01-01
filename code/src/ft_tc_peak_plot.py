"""Two complementary cuts: response budget at contact and peaks before contact."""
import argparse
from pathlib import Path

from ft_tc_global_report import write, sha
from ft_tc_open_trace import demand
from ft_tc_peak_audit import MODULES
from ft_tc_peak_band import Surface, point, arc
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified


def middle(p):
    return (float(p[0])+float(p[1]))/2


def draw(folder,path):
    import matplotlib as mpl
    mpl.use("Agg")
    from matplotlib import pyplot as plt, font_manager
    files = [folder/"chart.json",folder/"audit.json",folder/"signal.json"]
    surf = Surface(files[0])
    audit,signal = map(verified,files[1:])
    demand(signal["passed"] and audit["passed"],"inputs")
    rows = []
    d = point(".40024")
    for i in range(101):
        t = point(".124")+point(".0036")*i/100
        demand(surf.section(t,d).jets[1][0,0].hi<0,"not in pocket")
        z = arc(surf,t,d)
        rows.append({k:z[k].pair() for k in ("T","g","P","Q")})
    peaks = audit["peaks"]["primary"]
    for p in ("P","Q"):
        rows.append({k:peaks[p][k] for k in rows[0]})
    rows.sort(key=lambda r:middle(r["g"]))
    fonts = ("Microsoft YaHei","PingFang SC","Noto Sans CJK SC","Source Han Sans SC","SimHei")
    font = next(k for k in fonts if k in {f.name for f in font_manager.fontManager.ttflist})
    ink,muted = "#16334b","#456478"
    blue,red,green = "#176996","#B64327","#00756B"
    mpl.rcParams.update({"font.family":[font,"DejaVu Sans"],"mathtext.fontset":"dejavusans",
        "font.size":11,"text.color":ink,"axes.labelcolor":ink,"xtick.color":muted,
        "ytick.color":muted,"axes.edgecolor":"#B8C9D3","axes.unicode_minus":False})
    fig = plt.figure(figsize=(14.5,6.4))
    fig.text(.053,.908,"升温进入超辐射相时，光子密度跳幅与潜热在不同耦合处达到最大",fontsize=21,weight="bold")
    fig.text(.054,.84,r"平衡量子 Dicke–Ising 链      $J=-0.2$，$\omega=1$      每次升温固定 $g$，峰值比较取各样本的共存点。",color=muted,fontsize=12)
    a,b = fig.add_axes([.08,.22,.38,.46]),fig.add_axes([.56,.22,.397,.46])
    a.set_title(r"A    切触点附近的零场自旋响应    $\alpha=-a_2$",loc="left",pad=22,weight="bold",fontsize=13)
    b.set_title(r"B    一级入口的两种信号    $\Delta=0.40024$",loc="left",pad=22,weight="bold",fontsize=13)
    env = audit["touch"]
    y,w,v = [1000*middle(env[k]) for k in ("weight","local","alpha_t")]
    for ax in (a,b):
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#E3EBEF",lw=1)
    a.bar([0,1,2],[y,w,v],bottom=[0,y,0],color=[blue,red,green],width=.58,zorder=3)
    a.set_ylim(0,5.2)
    a.set_xlim(-.65,2.65)
    a.set_xticks([0,1,2],["邻域概率变化","给定邻域的响应变化","净效应"])
    a.set_ylabel(r"$10^3\,d\alpha/dT$  的分解")
    for i,(u,h) in enumerate(((y,y),(w,y),(v,v))):
        a.text(i,h+.12,f"{u:+.4f}",ha="center",weight="bold",fontsize=13,color=(blue,red,green)[i])
    a.hlines([y,v],[.29,1.29],[.71,1.71],linestyle="--",color=muted)
    gx = lambda r:(middle(r["g"])-.54774)*1e6
    for k,label,color in (("Q","潜热 Q",red),("P","光子密度跳幅 P",blue)):
        g = gx(peaks[k])
        mx = middle(peaks[k][k])
        b.plot([gx(r) for r in rows],[100*middle(r[k])/mx for r in rows],
               lw=2.6,color=color,label=label)
        b.plot(g,100,marker="o",color=color,ms=7)
        b.vlines(g,91,100,color=color,ls="--",lw=1.1)
    b.set_xlim(-2.7,4.3)
    b.set_ylim(91,101.5)
    b.set_yticks([92,94,96,98,100])
    b.set_xlabel(r"耦合偏移  $10^6(g-0.54774)$")
    b.set_ylabel("相对各自峰值  (%)")
    b.legend(loc="lower center",frameon=True,facecolor="white",edgecolor="white",ncol=2,fontsize=10)
    x,z = gx(peaks["Q"]),gx(peaks["P"])
    b.annotate("",xy=(x,96.3),xytext=(z,96.3),arrowprops=dict(arrowstyle="<->",color=ink,lw=1.4))
    b.text((x+z)/2,95.2,r"$%.3f\times 10^{-6}$"%(z-x),ha="center",fontsize=12)
    fig.text(.054,.065,r"A 取低温切触点。B 仅放大峰顶，$P=(\Delta|\varphi|)^2$，两条曲线分别归一化。虚线标注模型峰位，未包含仪器噪声或有限尺寸展宽。",color=muted,fontsize=11)
    path.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(path,dpi=145)
    plt.close(fig)
    return dict(**provenance((*MODULES,"peak_plot"),files),image=path.name,sha256=sha(path),
                passed=True,font=font,matplotlib=mpl.__version__,samples=rows)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    opt = parser.parse_args()
    dest = opt.output.resolve()
    if dest.exists() or dest.with_suffix(".json").exists():
        raise FileExistsError(dest)
    write(dest.with_suffix(".json"),draw(opt.input.resolve(),dest))
