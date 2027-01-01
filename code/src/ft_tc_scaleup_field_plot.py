"""Draw field trends and a separate local phase-boundary illustration."""
import argparse
import json
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter

from ft_tc_global_report import sha,write
from ft_tc_scale_field import provenance
from ft_tc_open_trace import demand

NAVY="#18344d"
RED="#b6532d"
BLUE="#026f83"
GREEN="#2a8051"
GREY="#5c7287"
GOLD="#bb7904"


def setup():
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
        "axes.labelcolor":NAVY,"axes.edgecolor":"#a8b7c5","xtick.color":"#41566a",
        "ytick.color":"#41566a","axes.spines.right":False,"axes.spines.top":False,
        "mathtext.fontset":"dejavusans","legend.frameon":False,"legend.fontsize":9,
        "axes.titlecolor":NAVY,"axes.titleweight":"bold","axes.titlelocation":"left",
        "axes.titlepad":9,"axes.titlesize":11.4,"text.color":NAVY})


def value(x):
    return sum(map(float,x))/2


def profiles(data):
    setup()
    fig,axes=plt.subplots(2,2,figsize=(12.6,8.2))
    fig.subplots_adjust(left=.085,right=.969,bottom=.12,top=.845,wspace=.245,hspace=.52)
    fig.text(.055,.943,"Where do the two coexistence maxima separate?",size=18,weight="bold")
    fig.text(.055,.904,r"Equilibrium Dicke–Ising chain     /     $J=-0.2$     $\omega=1$"
             "      •      P is the coherent photon jump, Q the signed latent heat per spin",color=GREY)
    a,b,c,d=axes.flat
    for ax in axes.flat:
        ax.grid(axis="y",color="#e3ebef",lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    cases=[(float(r["label"]),r["accelerated"][-1]) for r in data["scan"]["cases"]
           if .225<=float(r["label"])<=.3995]
    x=[k for k,_ in cases]
    a.set_title("A    Resolved positive-temperature peaks")
    for key,name,col,mark in (("P","Photon jump",BLUE,"o"),("Q","Latent heat",RED,"s")):
        t=[u[key+"_peak"]["T"] for _,u in cases]
        a.plot(x,t,marker=mark,ls="-",lw=1.3,color=col,ms=5.6,mec="white",label=name)
    a.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"Peak temperature",ylim=(.04,.22))
    a.legend(loc="lower right")
    b.set_title("B    A larger jump need not make its maximum clearer")
    for name,col,mark,vals in [(r"$P_{\rm max}$",BLUE,"o",[u["P_peak"]["P"] for _,u in cases]),
                (r"$Q_{\rm max}$",RED,"s",[u["Q_peak"]["Q"] for _,u in cases]),
                (r"$P_{\rm max}-P(0)$",GREEN,"^",[u["increase"] for _,u in cases])]:
        b.semilogy(x,vals,color=col,lw=1.3,marker=mark,ms=5.6,mec="white",label=name)
    b.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"Signal per spin")
    b.legend(loc="upper right",ncol=3,columnspacing=.9,handlelength=1.35,
             bbox_to_anchor=(1,1.01),fontsize=8.2)
    b.set_ylim(3e-7,1)
    c.set_title("C    Initial low-temperature tendency")
    for n,col in ((10,GREY),(14,GOLD),(22,BLUE)):
        rows=data[str(n)]["cases"]
        c.plot([v["delta"] for v in rows],[-v["gap_x"] for v in rows],
               marker="o",ms=4.3,lw=1.25,mec="white",color=col,label=f"n = {n}")
    c.axhline(0,lw=.8,color=NAVY)
    dg=data["22"]["root"]["delta"]
    c.scatter([dg],[0],marker="D",color=RED,s=50,zorder=5,ec="white")
    c.annotate(f"{dg:.6f}  (n = 22)",(dg,0),xytext=(.187,-.056),color=RED,
               arrowprops=dict(arrowstyle="-",color=RED,lw=.8))
    c.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"$-\partial_x\Gamma_n$  at  $x_c(0)$",
          xlim=(.11,.36),ylim=(-.125,.84))
    c.legend(loc="upper left",ncol=1)
    c.text(.255,.18,"Initial increase",color=BLUE,fontsize=9)
    d.set_title("D    Entropy contrast near the order change")
    z=data["sections"]["cases"]
    d.axhline(0,color=NAVY,lw=.85)
    xx=[float(v["delta"]) for v in z]
    yy=[value(v["Q_over_P"]) for v in z]
    d.scatter(xx,yy,c=[BLUE if y>0 else RED for y in yy],s=30,zorder=3,ec="white")
    cross=value(data["fold"]["delta"])
    d.scatter([cross],[0],s=55,c=GOLD,marker="D",zorder=6,ec="white")
    d.annotate(r"$\Delta_* \simeq 0.044819$",(cross,0),xytext=(.095,-.023),color=GOLD,
               arrowprops=dict(arrowstyle="-",color=GOLD,lw=.8))
    d.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"$\lim_{T\to T_+^-} Q/P$",ylim=(-.051,.060))
    fig.text(.055,.031,"A–B   Spin-ring extrapolation, n ≤ 14. Lines guide the eye."
             "     C   Excitation gaps from finite rings.     D   Infinite-chain root enclosures.",
             color=GREY,size=9.1)
    return fig


def topology(data):
    setup()
    fig=plt.figure(figsize=(12.8,7.65))
    fig.text(.055,.938,"The boundary minimum crosses the tricritical line",size=18,weight="bold")
    fig.text(.055,.895,r"Local leading terms in $u=T-T_c(\Delta)$"
             "     •     Solid curves are first order, dashed curves continuous."
             "     •     Above each boundary the cavity is ordered.",color=GREY)
    z=data["fold"]["constants"]
    left,right=value(z["B_first"]),value(z["B_cont"])
    ratio=right/left
    # Outside the centre plot scale s=B_-u/|A|, y=4 alpha B_-(g-g_tc)/(g_tc A^2).
    # At A=0 take any positive reference replacing |A| in both scales.
    names=["A    Two finite jumps","B    One finite jump, one continuous",
           "C    Two continuous crossings"]
    labels=[r"$\Delta < \Delta_*$",r"$\Delta = \Delta_*$",r"$\Delta > \Delta_*$"]
    bounds=[(-2.13,.58,-1.24,1.28),(-1.23,.79,-.24,1.70),(-.37,.76,-.30,.52)]
    for i,(sign,level,lim) in enumerate(zip((-1,0,1),(-.5,.75,-.5/ratio),bounds)):
        ax=fig.add_axes([.073+.313*i,.50,.263,.31])
        ax.set_title(names[i],fontsize=10.6)
        ax.set_xlim(lim[:2])
        ax.set_ylim(lim[2:])
        ax.axhline(0,color="#c2cfd9",lw=.8)
        ax.axvline(0,color="#c2cfd9",lw=.8)
        ax.axhline(level,ls="-",lw=1.3,color=GOLD)
        for lo,hi,coef,color,ls in [(lim[0],0,1,RED,"-"),(0,lim[1],ratio,BLUE,"--")]:
            x=np.linspace(lo,hi,240)
            y=coef*x*x-2*sign*x
            ax.plot(x,y,color=color,ls=ls,lw=2.1)
            ax.fill_between(x,y,lim[3],where=y<=lim[3],color=color,alpha=.065)
            xs=np.roots([coef,-2*sign,-level])
            for v in xs:
                if abs(v.imag)<1e-10 and lo<v.real<hi:
                    ax.scatter([v.real],[level],s=56,color=color,ec="white",zorder=5)
        ax.scatter([0],[0],color=NAVY,marker="D",ec="white",s=44,zorder=7)
        ax.text(.04 if not i else .5,.87,labels[i],transform=ax.transAxes,color=NAVY,
                ha="left" if not i else "center",size=10)
        ax.set_xlabel(r"Scaled temperature offset $s$")
        if not i:
            ax.set_ylabel(r"Scaled coupling offset $y$")
        ax.tick_params(length=3,labelsize=8.6)
    fig.text(.055,.372,r"Local form    $y = B_\pm s^2/B_- - 2\,{\rm sign}(A)\,s$"
             r"       /       $B_+/B_-\approx 4.207$       /       $A=\partial_T\alpha(T_c,\Delta)$"
             "       /       Gold lines indicate fixed coupling.",color=GREY,size=9.3)
    fig.text(.055,.302,"Two fixed-coupling tests from global free-energy comparisons",
             size=12,weight="bold")
    cases=data["witness"]
    for i,(key,color,lo,hi) in enumerate((("first",RED,.2067,.2097),("second",BLUE,.21732,.2185))):
        v=cases[key]
        ax=fig.add_axes([.075+.477*i,.175,.387,.055])
        ax.set_title(rf"$\Delta={value(v['delta']):.2f}$    $g={value(v['g']):.7f}$",
                     size=10,pad=4)
        a,b=map(float,v["entry"]["T"])
        c,d=map(float,v["exit"]["T"])
        ax.axvspan(a,b,fc="#ead8ce",ec=color,hatch="///",lw=1)
        ax.axvspan(c,d,fc="#ead8ce",ec=color,hatch="///",lw=1)
        ax.axvspan(b,c,color=color,alpha=.95)
        ax.text((b+c)/2,.5,"Superradiant",color="white",ha="center",va="center",
                weight="bold",fontsize=9.5)
        ax.set_xlim(lo,hi)
        ax.set_yticks([])
        if i:
            ax.set_xticks([a,c])
            ax.xaxis.set_major_formatter(StrMethodFormatter("{x:.7f}"))
        else:
            ax.set_xticks([(a+b)/2,(c+d)/2],[f"[{a:.4f}, {b:.4f}]",f"[{c:.5f}, {d:.5f}]"])
        ax.tick_params(axis="x",length=3,labelsize=8.4)
        ax.set_xlabel("Temperature T",fontsize=9.4)
        for side in ("left","bottom"):
            ax.spines[side].set_visible(False)
    fig.text(.055,.041,"Red hatching bounds possible switching temperatures. The two blue boundaries"
             " are individually isolated. The plots show only the indicated neighborhoods.",
             color=GREY,fontsize=9)
    return fig


def render(folder):
    paths=[folder/(k+".json") for k in ("fold","scan","sections","witness")]
    paths.extend(folder/"gaps"/(str(n)+".json") for n in (10,14,22))
    data={p.stem:json.loads(p.read_bytes()) for p in paths}
    demand(all(d["passed"] for d in data.values()),"missing computations")
    figures={}
    for f in (profiles,topology):
        fig=f(data)
        image=folder/(f.__name__+".png")
        fig.savefig(image,dpi=165,facecolor="white")
        plt.close(fig)
        figures[image.name]=sha(image)
    return dict(**provenance(("scaleup_field_plot","open_trace","scale_field","global_report"),
                             paths),passed=True,figures=figures)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists() or any((args.output.parent/(name+".png")).exists()
                                   for name in ("profiles","topology")):
        raise FileExistsError(args.output)
    write(args.output,render(args.output.parent.resolve()))
