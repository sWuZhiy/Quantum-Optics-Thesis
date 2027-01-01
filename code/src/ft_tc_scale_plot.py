"""Order-parameter jump and latent heat at the two thermal tricritical entries.

The top row shows fixed-g heating paths at Delta=.40024. The lower row
normalizes each jump by its predicted power of the distance to the chosen
endpoint. Only intervals from the audited data set define the plotted points.
"""
import argparse
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import platform

import numpy as np

from ft_tc_global_report import ROOT, sha, write
from ft_tc_open_trace import demand

RUN = ROOT/"results/runs/2027-01-01-ft-tc-scaling"
INPUT = (RUN/"scaling.json", RUN/"window.json")
CODE = [Path(__file__).resolve().with_name(f"ft_tc_{name}.py")
        for name in ("scale_plot","global_report","open_trace")]
SIZE = (16,11.4)
DPI = 160
DELTA = D(".40024")
ORIGIN = D(".54772")
LIMIT = D(".547762")
ORDER = (1,0)  # lower g/higher temperature on the left
QUANTITIES = ("phi", "Q")


def interval(pair):
    lo,hi=map(D,pair)
    demand(lo.is_finite() and hi.is_finite() and lo<=hi,"invalid interval")
    return lo,hi


def mid(pair):
    a,b=interval(pair)
    return (a+b)/2


def overlaps(a,b):
    p,q=interval(a)
    r,s=interval(b)
    return p<=s and r<=q


def offset(g):
    return float((g-ORIGIN)*10**6)


def read():
    scale,window=(json.loads(p.read_bytes()) for p in INPUT)
    for source in (scale,window):
        demand((D(source["J"]),D(source["omega"]))==(D("-.2"),1),"wrong model")
        for k,digest in source["hashes"].items():
            path=(ROOT/k).resolve()
            demand(path.is_relative_to(ROOT) and sha(path)==digest,"stale source "+k)
    low,high=interval(window["g"])
    demand(window["passed"] and low<=ORIGIN<LIMIT<=high,"outside heating audit")
    ref=window["thresholds"]["example"]
    ends=scale["ends"]
    demand(scale["passed"] and D(scale["delta"])==D(ref["delta"])==DELTA and
           len(ends)==2,"wrong section")
    for i,g,t in ((1,"g_lower","T_plus"),(0,"g_upper","T_minus")):
        demand(overlaps(ends[i]["g"],ref[g]) and overlaps(ends[i]["T"],ref[t]),
               "endpoint mismatch")
    return scale


def data(scale):
    with localcontext() as ctx:
        ctx.prec=95
        ends=scale["ends"]
        eg=[mid(e["g"]) for e in ends]
        demand(ORIGIN<eg[1]<eg[0]<LIMIT,"coupling range")
        amplitudes={k:[float(mid(e["A_"+k])) for e in ends] for k in QUANTITIES}
        demand(min(map(min,amplitudes.values()))>0,"amplitudes")
        rows=[]
        widest={k:D(0) for k in QUANTITIES}
        for r in scale["rows"]:
            i=r["end"]
            demand(i in ORDER,"endpoint index")
            g=mid(r["g"])
            demand(eg[1]<g<eg[0],"point outside first-order interval")
            a,b=interval(ends[i]["g"])
            l,h=interval(r["g"])
            diff=(l-b,h-a) if i==1 else (a-h,b-l)
            demand(interval(r["delta"])[0]>0 and overlaps(r["delta"],diff),
                   "distance mismatch")
            dist=mid(r["delta"])
            rec=dict(g=offset(g),end=i,dist=float(dist),tag=r["tag"])
            for k in QUANTITIES:
                lo,hi=interval(r[k])
                demand(lo>0,"nonpositive jump")
                widest[k]=max(widest[k],(hi-lo)/lo)
                rec[k]=float(mid(r[k]))
                rec["scaled_"+k]=float(mid(r[k])/(dist.sqrt() if k=="phi" else dist))
            rows.append(rec)
    demand(all(a["g"]<b["g"] for a,b in zip(rows,rows[1:])),"coupling order")
    demand(all(sum(row["end"]==k for row in rows)>=2 for k in ORDER),"missing branch")
    for i in ORDER:
        demand(sorted(q["dist"] for q in rows if q["end"]==i and q["tag"].startswith("1e-"))
               ==[float("1e-"+str(j)) for j in range(14,4,-1)], "distance series")
    return eg,amplitudes,rows,{k:str(v) for k,v in widest.items()}


def draw(values,path):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.ticker import LogFormatterMathtext, MaxNLocator

    eg,amplitudes,rows,widths=values
    available={f.name for f in font_manager.fontManager.ttflist}
    fonts=("Microsoft YaHei","PingFang SC","Noto Sans CJK SC","Source Han Sans SC","SimHei")
    font=next((name for name in fonts if name in available),None)
    demand(font,"Chinese font required")
    ink,muted,edge="#152F43","#466073","#A8BCC1"
    peach,aqua="#FCE7CD","#DDF1F2"
    warm,cool="#A0461B","#126E75"
    colors=["#7334A3","#146A9B"]
    markers=["D","o"]
    mpl.rcParams.update({"font.family":[font,"DejaVu Sans"],"mathtext.fontset":"dejavusans",
                         "font.size":12,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":muted,"ytick.color":muted,"axes.edgecolor":edge})
    fig=plt.figure(figsize=SIZE,facecolor="white")
    fig.text(.05,.942,"升温进入超辐射相时，跳幅和潜热怎样消失",weight="bold",fontsize=22)
    fig.text(.958,.948,r"$\Delta=0.40024\quad J=-0.2\quad \omega=1$",ha="right",fontsize=14,color=muted)
    fig.text(.05,.891,"每个点对应一次固定耦合升温。两个三临界点之间发生一级相变，两侧连续相变的跳幅与潜热均为零。",
             fontsize=13,color=muted)

    def axes(left,bottom,title):
        ax=fig.add_axes([left,bottom,.385,.245])
        ax.set_title(title,pad=11,weight="bold",fontsize=13.5,loc="left")
        ax.tick_params(length=0,pad=6,labelsize=11)
        for k,v in ax.spines.items():
            v.set_visible(k in ("bottom","left"))
            v.set_linewidth(.75)
        return ax

    top=[axes(.092,.574,"A    腔位移跳幅"),axes(.575,.574,"B    每站吸收的潜热")]
    bottom=[axes(.092,.137,"C    跳幅除以耦合距离的平方根"),
            axes(.575,.137,"D    潜热除以耦合距离")]
    left,right=[offset(eg[i]) for i in ORDER]
    end=offset(LIMIT)
    for ax,k,factor,ylabel in zip(top,QUANTITIES,(1e3,1e8),
                                  (r"$10^3\,\Delta|\varphi|$",r"$10^8\,Q$"),strict=True):
        yy=np.array([0]+[r[k] for r in rows]+[0])*factor
        xx=np.array([left]+[r["g"] for r in rows]+[right])
        demand(np.all(np.diff(xx)>0),"x display precision")
        for a,b,label,face,txt in [(0,left,"连续",aqua,cool),
                                  (left,right,"一级",peach,warm),
                                  (right,end,"连续",aqua,cool)]:
            ax.axvspan(a,b,lw=0,facecolor=face)
            ax.text((a+b)/2,.91,label,transform=ax.get_xaxis_transform(),color=txt,fontsize=11.5,
                    ha="center",va="center",weight="bold")
        ax.grid(axis="y",color="white",lw=1.2)
        ax.set(xlim=(0,end),ylim=(-.06*yy.max(),1.29*yy.max()),xticks=np.arange(0,41,5))
        ax.set_xlabel(r"耦合偏移  $10^6(g-0.54772)$",labelpad=6)
        ax.set_ylabel(ylabel,labelpad=8)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.plot(xx,yy,color=ink,lw=1.7,zorder=3)
        ax.plot(xx[1:-1],yy[1:-1],ls="",marker="o",mfc="white",mec=ink,ms=4.8,mew=1.25,zorder=4)
        for i,x,w,label in [(1,left,0,r"$g_{\rm L}$"),(0,right,end,r"$g_{\rm R}$")]:
            ax.plot([w,x],[0,0],lw=2,color=cool,zorder=3)
            ax.axvline(x,ls=(0,(4,3)),lw=1.2,color=colors[i],zorder=2)
            ax.annotate(label,(x,.77),xycoords=("data","axes fraction"),
                        xytext=((-10 if i==1 else 10),0),textcoords="offset points",
                        color=colors[i],ha="right" if i==1 else "left",fontsize=14)
            ax.plot(x,0,marker=markers[i],color=colors[i],ms=7,zorder=5)

    fig.text(.05,.456,r"从一级区内靠近端点，距离 $\delta=|g-g_j|$ 越小越接近三临界。",fontsize=12.4)
    handles=[Line2D([],[],marker=markers[i],color=colors[i],ms=6,lw=1.5,mfc="white",mew=1.6,
                    label=(fr"左端 $g_{{\rm L}}\approx{eg[i]:.8f}$" if i else
                           fr"右端 $g_{{\rm R}}\approx{eg[i]:.8f}$")) for i in ORDER]
    handles.append(Line2D([],[],color=muted,ls=(0,(4,3)),lw=1.3,label="对应的渐近振幅"))
    fig.legend(handles=handles,loc="center right",bbox_to_anchor=(.972,.462),ncol=3,
               frameon=False,fontsize=11.6,handletextpad=.6,columnspacing=1.35)
    for ax,k,factor,ylabel in zip(bottom,QUANTITIES,(1.,1e3),
                       (r"$\Delta|\varphi|/\sqrt{\delta}$",r"$10^3\,Q/\delta$"),strict=True):
        ax.set_xscale("log")
        ax.set_xticks([10.**k for k in (-14,-12,-10,-8,-6,-5)])
        ax.xaxis.set_major_formatter(LogFormatterMathtext(base=10))
        ax.tick_params(axis="x",which="minor",color=edge,length=2.5)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_facecolor("#F5F9FB")
        ax.grid(color="#DDE8ED",lw=.8)
        ax.set_ylabel(ylabel,labelpad=8)
        ax.set_xlabel(r"到相应端点的耦合距离 $\delta$（对数坐标）",labelpad=6)
        for i in ORDER:
            series=sorted((r["dist"],factor*r["scaled_"+k]) for r in rows
                          if r["end"]==i and r["tag"].startswith("1e-"))
            x,y=zip(*series)
            c=colors[i]
            ax.axhline(factor*amplitudes[k][i],color=c,ls=(0,(4,3)),lw=1.5,zorder=2)
            ax.plot(x,y,color=c,lw=1.6,zorder=3,marker=markers[i],ms=5,
                    mfc="white",mec=c,mew=1.4)
            ax.annotate(f"{factor*amplitudes[k][i]:.4f}",(1e-10,factor*amplitudes[k][i]),
                        xytext=(0,6),textcoords="offset points",ha="center",va="bottom",
                        fontsize=10.5,color=c,weight="bold")
        ax.margins(x=.055,y=.17)
    fig.text(.05,.034,f"A、B 图显示 {len(rows)} 个共存点。C、D 图从两端各取 10 点。点取区间中值，连接采样点的实线只作引导，虚线标注的是按纵轴单位换算的渐近值。",
             color=muted,fontsize=11.7)
    with path.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=DPI,metadata={"Script":sha(Path(__file__))})
    plt.close(fig)
    return dict(font=font,matplotlib=mpl.__version__,python=platform.python_version(),numpy=np.__version__)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    dst=parser.parse_args().output
    meta=dst.with_name(dst.stem+"-plot.json")
    demand(dst.suffix==".png" and not meta.exists() and not dst.exists(),"fresh outputs required")
    hashes={p.relative_to(ROOT).as_posix():sha(p) for p in (*INPUT,*CODE)}
    doc=read()
    values=data(doc)
    eg,amps,rows,widths=values
    dst.parent.mkdir(parents=True,exist_ok=True)
    versions=draw(values,dst)
    demand(all(sha(ROOT/k)==v for k,v in hashes.items()),"source changed")
    write(meta,dict(seed=None,J="-0.2",omega="1",delta=str(DELTA),scale_base=doc["base"],
                    hashes=hashes,software=versions,dpi=DPI,g_display=[str(ORIGIN),str(LIMIT)],
                    endpoint_order=["right","left"],g=[str(v) for v in eg],amplitudes=amps,
                    count_by_endpoint=[sum(r["end"]==i for r in rows) for i in range(2)],
                    scaled_panel_tags=["1e-"+str(j) for j in range(14,4,-1)],
                    max_relative_interval_width=widths,
                    scope="Sample midpoints and visual guides only. Dashed lines are asymptotic.",
                    image=dst.name,sha256=sha(dst)))


if __name__=="__main__":
    main()
