"""Two thermodynamic extrema vs. the finite equilibrium state of the light mode."""
import argparse
from pathlib import Path

from ft_tc_global_report import sha, write
from ft_tc_low_peaks import MODULES
from ft_tc_low_refine import Refined
from ft_tc_low_resolution import read
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, provenance
from ft_tc_scale_series import mid
from ft_tc_upper_join import verified


def avg(x):
    return (float(x[0])+float(x[1]))/2


def draw(folder,path):
    import matplotlib as mpl
    mpl.use("Agg")
    from matplotlib import pyplot as plt, font_manager
    files = [folder/(f+".json") for f in ("chart","moments","window","refined","resolution","photon","axis")]
    base,fine,win,peaks,res = map(verified,files[:5])
    light,axis = map(read,files[5:])
    demand(all(d["passed"] for d in (win,peaks,res)),"upstream")
    fonts = ("Microsoft YaHei","PingFang SC","Noto Sans CJK SC","Source Han Sans SC","SimHei")
    font = next(k for k in fonts if k in {f.name for f in font_manager.fontManager.ttflist})
    ink,muted,blue,red,green = "#143248","#476578","#17649C","#BF4829","#00766B"
    mpl.rcParams.update({"font.family":[font,"DejaVu Sans"],"mathtext.fontset":"dejavusans",
        "font.size":11,"text.color":ink,"axes.labelcolor":ink,"xtick.color":muted,
        "ytick.color":muted,"axes.edgecolor":"#B8C9D3","axes.unicode_minus":False})
    fig = plt.figure(figsize=(14,9.8))
    fig.text(.055,.935,"降低纵场让两种峰更易分开，小环的光场仍被涨落展宽",fontsize=21,weight="bold")
    fig.text(.055,.886,r"平衡 Dicke–Ising 链    $J=-0.2$，$\omega=1$      上排沿无限链共存线比较不同耦合。下排保留量子腔，在固定参数下计算热态。",color=muted,fontsize=12)
    a,b,c,d = [fig.add_axes([x,y,.382,.256]) for y in (.548,.154) for x in (.083,.566)]
    for ax in (a,b,c,d):
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#E2EBF0",lw=.9)
    curves = {}
    for ax,idx,tag in ((a,1,"A"),(b,0,"B")):
        z = peaks["cases"][idx]
        w = win["sections"][idx]
        label = z["delta"]
        chart = Refined(dict(base=base,fine=fine),label,point(z["cut"]))
        left,right = [mid(box(w[k])) for k in ("T_minus","T_plus")]
        points = []
        for i in range(1,90):
            y = chart.arc(left+(right-left)*i/90)
            points.append({k:y[k].pair() for k in ("T","P","Q","g")})
        for key in ("P","Q"):
            points.append({k:z[key][k] for k in points[0]})
        for t,g in ((left,w["g_upper"]),(right,w["g_lower"])):
            points.append(dict(T=t.pair(),P=["0","0"],Q=["0","0"],g=g))
        points.sort(key=lambda v:avg(v["g"]))
        curves[label] = points
        ppm = avg(z["metrics"]["g_ppm"])
        ax.set_title(tag+"    "+r"$\Delta="+label+r"$"+"       两峰相隔 %.2f ppm"%ppm,
                     loc="left",pad=16,fontsize=14,weight="bold")
        x = lambda v:(avg(v["g"])-.5477)*1e6
        for key,col,ls,name in (("Q",red,"--","潜热 Q"),("P",blue,"-","光子密度跳幅 P")):
            pos = x(z[key])
            ax.plot([x(v) for v in points],[avg(v[key])/avg(z[key][key]) for v in points],
                    ls,color=col,lw=2.5,label=name)
            ax.vlines(pos,0,1,color=col,lw=1,alpha=.45)
            ax.scatter(pos,1,s=56,color=col,zorder=6,edgecolors="white")
        ax.set_ylim(0,1.09)
        ax.set_ylabel("相对各自峰值")
        ax.set_xlabel(r"入口耦合  $10^6\,(g-0.5477)$")
        ax.legend(loc="lower center",fontsize=10,framealpha=.96,edgecolor="none")
    c.set_title(r"C    位移分布    $\Delta=0.4001$，跳幅峰附近",loc="left",pad=16,fontsize=14,weight="bold")
    for n,tag,col,ls,name in ((4,"P","#6D96B1","--",r"$N=4$"),(10,"P",blue,"-",r"$N=10$"),
                      (8,"strong",green,"-.",r"对照 $N=8,\,g=0.78$")):
        z, = [r for r in light["rows"] if r["delta"]=="0.4001" and r["peak"]==tag and r["N"]==n]
        p = z["p_phi"][:241]
        c.plot([.005*i for i in range(1-len(p),len(p))],p[:0:-1]+p,ls,color=col,lw=2.3,label=name)
    c.set_xlim(-1.21,1.21)
    c.set_ylim(bottom=0)
    c.legend(frameon=False,fontsize=10,loc="upper center",bbox_to_anchor=(.50,-.245),ncol=3)
    c.set_ylabel("概率密度")
    c.set_xlabel(r"腔位移  $\varphi=(a+a^\dagger)/(2\sqrt{N})$")
    d.set_title(r"D    两次制备的光子密度差    $N=10$",loc="left",pad=16,fontsize=14,weight="bold")
    bars = [r for r in axis["rows"] if r["N"]==10]
    for j,(key,col,name) in enumerate((("T_contribution",red,"改变温度"),("g_contribution",blue,"改变耦合"),("Q_minus_P",green,"合计"))):
        vals = [1000*z["decomposition"][key] for z in bars]
        d.bar([i+(j-1)*.225 for i in range(2)],vals,width=.20,color=col,label=name)
        for i,v in enumerate(vals):
            d.text(i+(j-1)*.225,max(v,0)+.036,"%+.3f"%v,ha="center",color=col,fontsize=10,weight="bold")
    d.set_ylim(-.08,1.46)
    d.set_ylabel(r"$10^3\,(Y_Q-Y_P)$  的分解")
    d.axhline(0,color=muted,lw=.8)
    d.set_xticks([0,1],[r"$\Delta="+z["delta"]+"$" for z in bars])
    d.legend(loc="upper center",bbox_to_anchor=(.5,-.245),ncol=3,frameon=False,fontsize=10)
    fig.text(.055,.023,r"$Y=\langle a^\dagger a\rangle/N$ 是给定热态的平均光子密度。提取跳幅 P 还需要在同一耦合下比较相界两侧。",fontsize=11,color=muted)
    fig.savefig(path,dpi=155,facecolor="white")
    plt.close(fig)
    names = (*MODULES,"low_plot","low_refine","low_moments","low_resolution","low_photon","low_axis")
    return dict(**provenance(names,files),font=font,matplotlib=mpl.__version__,curves=curves,
                image=path.name,sha256=sha(path),passed=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    png = args.output.with_suffix(".png")
    if args.output.exists() or png.exists():
        raise FileExistsError(args.output)
    png.parent.mkdir(parents=True,exist_ok=True)
    write(args.output,draw(args.input.resolve(),png))
