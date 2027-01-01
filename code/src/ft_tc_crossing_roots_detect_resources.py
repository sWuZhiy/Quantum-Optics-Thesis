"""Reproduce the ring-size and readout-cost comparison. No fitted curves."""
import argparse
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from ft_tc_crossing_roots_detect_plot import NAVY,BLUE,RED,GREY,GREEN,SAND
from ft_tc_crossing_roots_detect_static import OUT,provenance,write,demand
from ft_tc_upper_join import verified
from ft_tc_global_report import sha


def draw(band,fine,thermal,sharp):
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10.4,"text.color":NAVY,
        "axes.labelcolor":NAVY,"axes.edgecolor":"#ABBCC4","xtick.color":GREY,
        "ytick.color":GREY,"axes.spines.right":False,"axes.spines.top":False,
        "mathtext.fontset":"dejavusans","legend.frameon":False,"legend.fontsize":10,
        "axes.titlecolor":NAVY,"axes.titleweight":"bold","axes.titlelocation":"left",
        "axes.titlepad":27,"axes.titlesize":12.5})
    fig,(a,b)=plt.subplots(1,2,figsize=(13.2,6.4))
    fig.subplots_adjust(left=.088,right=.97,bottom=.295,top=.745,wspace=.28)
    fig.text(.044,.936,"Resources for two equilibrium readout protocols",size=18,weight="bold")
    fig.text(.045,.888,r"Dicke–Ising ring     /     $J=-0.2$     $\Delta=0.04$     $g=0.425193$"
             r"     $\omega=1$          95% joint success target across four temperatures",size=11,color=GREY)
    aa=[.84,70]
    bb=[.12,10]
    for i,(ax,lim,x,labels) in enumerate(((a,aa,[1,2,5,10,20,40,60],["1","2","5","10","20","40","60"]),
                              (b,bb,[.16,.35,.7,1.5,3,6,10],["0.16","0.35","0.7","1.5","3","6","10"]))):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(.72,4600)
        ax.set_xlim(*lim)
        ax.set_xticks(x,labels)
        ax.set_yticks([1,3,10,30,100,300,1000,3000],
                      ["1","3","10","30","100","300","1,000","3,000"])
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.tick_params(length=0,pad=6)
        ax.grid(axis="y",color="#dce6e9",lw=.8)
        ax.set_axisbelow(True)
        ax.set_xlabel("Ring size N  ("+("millions" if i==0 else "trillions")+" of spins)",labelpad=9)
    a.set_ylabel("Samples per temperature",labelpad=10)
    a.set_title("A    Optical classification")
    b.set_title("B    Calorimetry and optical jumps")
    a.text(0,1.055,"Low, high, middle, low   /   position samples",color=GREY,
           transform=a.transAxes,size=9.9)
    b.text(0,1.055,"5% tolerance   /   energy samples, plus one position sample",color=GREY,
           transform=b.transAxes,size=9.9)
    def path(ax,x,y,label,col,marker):
        ax.step(x+[ax.get_xlim()[1]],y+[y[-1]],where="post",color=col,lw=1.8,zorder=2)
        ax.plot(x,y,marker=marker,ms=5.4,color=col,lw=0,label=label,zorder=3)
    lopt=fine["necessary"][-1]["last"]/1e6
    uopt=fine["sufficient"]["n"]/1e6
    lheat=sharp["necessary"]["last"]/1e12
    uheat=sharp["sufficient"]["n"]/1e12
    for idx,key in enumerate(("clean","noisy")):
        x=[r["first"]/1e6 for r in band[key]["table"]]
        y=[r["shots"] for r in band[key]["table"]]
        if idx==0:
            x.append(uopt)
            y.append(1)
        path(a,x,y,["Ideal quadrature","Extra detector error"][idx],[BLUE,RED][idx],["o","s"][idx])
    x,y=map(list,zip(*sorted([(r["n"]/1e12,r["m"]) for r in thermal["sufficient"] if r["m"]>1])))
    path(b,x+[uheat],y+[1],"Joint readout",GREEN,"o")
    z=thermal["necessary"]["last"]/1e12
    b.fill_between([bb[0],z],[z/bb[0],1],[1,1],color=SAND,label="Excluded by energy fluctuations",zorder=-1)
    for ax,lim,lo,hi,unit in ((a,aa,lopt,uopt,6),(b,bb,lheat,uheat,12)):
        ax.axvspan(lim[0],lo,ymin=.006,ymax=.054,color=SAND,zorder=-1)
        ax.plot([lo,hi],[1,1],color=NAVY,lw=2.,marker="|",ms=12,mew=1.5)
        ax.legend(loc="upper right",handlelength=1.4,labelspacing=.55)
        ax.text(.008,-.313,rf"One sample     ${lo:g} < N_{{\min}}/10^{{{unit}}} \leq {hi:g}$",
               weight="bold",transform=ax.transAxes,size=10.7)
    fig.text(.045,.068,"Steps give sufficient protocols. Shading excludes the indicated sample counts. "
             "In A the final step uses a separate two-threshold rule.",color=GREY,size=10.1)
    fig.text(.045,.029,"Intervals bracket the minimum ring size at one sample per measured quantity. "
             "The two panels use different temperature settings and targets.",color=GREY,size=10.1)
    return fig


def run(folder):
    src=[OUT/(k+".json") for k in ("band","refine","fourier","mixture")]
    fig=draw(*(verified(v) for v in src))
    target=folder/"resources.png"
    meta=folder/"resources.json"
    demand(not target.exists() and not meta.exists(),"output exists")
    fig.savefig(target,dpi=172)
    plt.close(fig)
    data=provenance(("crossing_roots_detect_resources","crossing_roots_detect_plot",
                     "crossing_roots_detect_static","upper_join","scale_field","global_report"),src)
    write(meta,dict(**data,matplotlib=mpl.__version__,figure=target.name,sha256=sha(target)))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--directory",type=Path,required=True)
    run(cli.parse_args().directory)
