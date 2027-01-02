"""Evidence ranges, conditional layers and overlap. The input limits follow the proofs."""
import argparse
from pathlib import Path
import json
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Patch
from ft_tc_threshold_moments import OUT,write,provenance,sha,demand

CODE=("threshold_moments","threshold_evidence","scale_field","global_report")
dark="#163448"
green="#096b64"
blue="#4476a2"
ochre="#bf6222"


def draw(path):
    names=("strip/audit","strip/window","exclude/rect","exclude/sides","exclude/heat",
           "transfer/replay","transfer/corridor","transfer/witness","band/cone","band/laplace")
    files=[OUT/(n+".json") for n in names]
    info=provenance(CODE,files)
    docs={k:json.loads(v.read_bytes()) for k,v in zip(names,files)}
    demand(all(q["passed"] for q in docs.values()),"input checks")
    center=docs["band/laplace"]["center"]
    font=next(q for q in ("Microsoft YaHei","SimHei","Noto Sans CJK SC")
              if any(s.name==q for s in fm.fontManager.ttflist))
    mpl.rcParams.update({"font.family":font,"font.size":11,"text.color":dark,
            "axes.edgecolor":dark,"xtick.color":dark,"ytick.color":dark})
    fig,axs=plt.subplots(2,1,figsize=(12.1,7.6))
    fig.subplots_adjust(left=.25,right=.91,top=.82,bottom=.147,hspace=.85)
    fig.text(.04,.932,"光子热增量反转的验证范围",fontsize=20,weight="bold")
    fig.text(.04,.874,"沿平衡共存线比较光子跳幅 P 与零温基准 $P_0$。每个纵场和温度都重新寻找相界。",fontsize=11)
    def base(ax,labels,title,lo,hi):
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0,pad=8)
        ax.set(xlim=(lo,hi),ylim=(-.6,len(labels)-.32),yticks=range(len(labels)),
               yticklabels=labels[::-1])
        ax.grid(axis="x",color="#d9e5e8",lw=.8)
        ax.set_title(title,loc="left",fontsize=13,pad=10,weight="bold")
    def bar(ax,y,l,h,c,label="",color="white",height=.62):
        ax.barh(y,h-l,left=l,height=height,color=c,zorder=2)
        ax.text((l+h)/2,y,label,color=color,va="center",ha="center",zorder=3,fontsize=10)
    ax=axs[0]
    base(ax,["两峰次序及潜热峰处下降","正温存在光子跳幅抬升","潜热峰处下降已验证","完整反转已验证"],"A    纵场 Δ",.14,.38)
    bar(ax,3,.14,.38,blue,"0.14 至 0.38")
    bar(ax,2,center,.22,ochre,"单带条件下")
    bar(ax,2,.22,.38,blue,"正温试探点检验")
    bar(ax,1,.145,.151,green)
    bar(ax,0,.37,.38,green)
    ax.text(.154,1,"0.145 至 0.151",va="center",color=green)
    ax.text(.367,0,"0.37 至 0.38",ha="right",va="center",color=green)
    ax.set_xticks([.14,.18,.22,.26,.30,.34,.38])
    ax=axs[1]
    base(ax,["半宽 0.000003","半宽 0.0000003","半宽 0.00000003","低温导数余项待证"],
         "B    以 Δ = 0.147693 为中心，排除正温 $P\\geq P_0$ 的温区",0,.10)
    for y,t in [(3,1/12),(2,1/14),(1,1/15)]:
        bar(ax,y,t,.1,green)
        ax.text(t-.001,y,f"T ≥ 1/{round(1/t)}",ha="right",va="center",color=green)
    bar(ax,0,0,.09,ochre,"若谱条件和热压误差界成立，B ≤ 0 时可排除正温抬升")
    ax.text(.101,2,"延伸至\n高温",color=green,va="center",fontsize=10)
    ax.set_xticks([0,.02,.04,.06,.08,.10])
    ax.text(.105,-.92,"温度 T",va="center",fontsize=10)
    fig.legend(handles=[Patch(color=c,label=l) for c,l in [(green,"无限链区间验证"),
               (blue,"连续插值及误差条件"),(ochre,"依赖低温谱假设")]],
               loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.5,.01))
    path.parent.mkdir(parents=True,exist_ok=True)
    dest=path.parent/"coverage.png"
    demand(not dest.exists() and info==provenance(CODE,files),"output")
    fig.savefig(dest,dpi=126)
    plt.close(fig)
    return dict(**info,image=dest.name,sha256=sha(dest),passed=True,font=font,mpl=mpl.__version__,
                scope="Overview of comparison domains, not a phase diagram.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,draw(dest))
