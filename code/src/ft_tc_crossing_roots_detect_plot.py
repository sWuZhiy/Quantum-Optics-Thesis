"""Reproduce the finite-ring threshold diagram from the interval certificates."""
import argparse
import math
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from ft_tc_crossing_roots_detect_static import OUT,provenance,write,demand
from ft_tc_upper_join import verified
from ft_tc_global_report import sha

NAVY="#173549"
BLUE="#006984"
RED="#B4481E"
GREY="#536C7B"
GREEN="#167048"
ICE="#E7F2F6"
SAND="#FBECE4"


def draw(base,fine):
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"text.color":NAVY,
        "axes.labelcolor":NAVY,"axes.edgecolor":"#ABBCC4","xtick.color":GREY,
        "ytick.color":GREY,"axes.spines.right":False,"axes.spines.top":False,
        "mathtext.fontset":"dejavusans","legend.frameon":False,"legend.fontsize":10,
        "axes.titlecolor":NAVY,"axes.titleweight":"bold","axes.titlelocation":"left",
        "axes.titlepad":17,"axes.titlesize":12.2})
    fig,(a,b)=plt.subplots(1,2,figsize=(13.2,5.75))
    fig.subplots_adjust(left=.081,right=.97,bottom=.24,top=.765,wspace=.295)
    fig.text(.044,.923,"One thermal crossing, opposite optical signals",size=19,weight="bold")
    fig.text(.045,.868,r"Equilibrium Dicke–Ising ring     /     $\Delta=0.04$     $g=0.425193$"
             r"     $J=-0.2$     $\omega=1$          $p_u(T)=\Pr(\sqrt{8/N}\,g|q|>u)$",
             size=11,color=GREY)
    for ax in (a,b):
        ax.grid(axis="y",color="#d5e1e6",lw=.75)
        ax.set_xlim(-.5,3.5)
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
        ax.tick_params(length=0,pad=7)
    a.set_title("A    Change on heating from 0.2067 to 0.2074")
    a.set_ylim(-.175,.635)
    a.axvspan(-.5,1.5,color=SAND,zorder=-1)
    a.axvspan(2.5,3.5,color=ICE,zorder=-1)
    a.axhline(0,color=NAVY,lw=1)
    a.text(.5,.42,"Opposite signs",ha="center",color=RED,size=9.7,weight="bold")
    a.text(3,.095,"Both rise",ha="center",color=BLUE,size=9.7,weight="bold")
    for j,row in enumerate(base["samples"]):
        for z,step,col in [(0,-.105,BLUE),(2,.105,RED)]:
            rec=row["tests"][z]
            l,h=map(float,rec["change"])
            x=j+step
            a.plot([x,x],[l,h],lw=5.5,color=col,solid_capstyle="butt",
                   label=r"$u="+str(float(rec["threshold"]))+r"$" if j==0 else None)
            a.plot([x,x],[l,h],"_",ms=10,mew=1.4,color=col)
    a.set_xticks(range(4),[str(r["n"]//1000000) for r in base["samples"]])
    a.set_xlabel("Ring size N (millions of spins)",labelpad=9)
    a.set_ylabel("Change in exceedance probability",labelpad=8)
    a.legend(loc="upper left",ncol=2,columnspacing=1.45,handlelength=1.15)
    b.set_title("B    A single threshold at one million spins")
    b.set_ylim(0,.397)
    b.axvspan(.5,2.5,color="#EBF5EF",zorder=-1)
    for x,name,col in [(0,"Normal",GREY),(1.5,"Superradiant",GREEN),(3,"Normal",GREY)]:
        b.text(x,.366,name,ha="center",color=col,size=9.7,weight="bold")
    row=fine["ranked"][0]
    demand(row["n"]==10**6 and float(row["threshold"][0])==.123,"gate")
    for j,v in enumerate(row["prob"]):
        l,h=map(float,v)
        col=GREEN if j in (1,2) else NAVY
        b.plot([j,j],[l,h],lw=7,color=col,solid_capstyle="butt")
        b.plot([j,j],[l,h],"_",ms=13,mew=1.5,color=col)
        b.text(j,h+.014,f"{math.floor(1000*l)/10:.1f}–{math.ceil(1000*h)/10:.1f}%",ha="center",size=9.5,color=col)
    b.set_xticks(range(4),fine["T"])
    b.set_xlabel("Preparation temperature T",labelpad=9)
    b.set_ylabel(r"Exceedance probability $p_{0.123}$",labelpad=8)
    fig.text(.045,.081,"Bars show bounds on equilibrium probabilities. Phase labels refer "
             "to the thermodynamic limit.",color=GREY,size=10.3)
    fig.text(.045,.038,"In A the opposite signs hold for every integer N from 2 to 4 million. "
             "Both signals increase for every N at or above 9 million.",color=GREY,size=10.3)
    return fig


def run(folder):
    src=[OUT/"reverse.json",OUT/"refine.json"]
    fig=draw(*(verified(v) for v in src))
    target=folder/"thresholds.png"
    meta=folder/"thresholds.json"
    demand(not target.exists() and not meta.exists(),"output exists")
    fig.savefig(target,dpi=166)
    plt.close(fig)
    data=provenance(("crossing_roots_detect_plot","crossing_roots_detect_static","upper_join",
                     "scale_field","global_report"),src)
    write(meta,dict(**data,matplotlib=mpl.__version__,figure=target.name,sha256=sha(target)))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--directory",type=Path,required=True)
    run(cli.parse_args().directory)
