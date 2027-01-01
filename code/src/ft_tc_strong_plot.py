"""An overview of the two sections. The samples illustrate separately certified claims."""
import argparse
from pathlib import Path

from ft_tc_global_report import sha, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

FILES = ("curves","cold","window","peaks9","join9","trade9","cold_variance","size_mean",
         "discrimination","peaks10","join10","trade10")


def avg(v):
    return sum(map(float,v))/2


def run(folder,dest):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.ticker import StrMethodFormatter
    paths=[folder/(key+".json") for key in FILES]
    data={k:verified(p) for k,p in zip(FILES,paths,strict=True)}
    demand(all(v["passed"] for v in data.values()),"certificates")
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
        "axes.labelcolor":"#203b51","axes.edgecolor":"#a8b7c5","xtick.color":"#41566a",
        "ytick.color":"#41566a","axes.spines.right":False,"axes.spines.top":False,
        "mathtext.fontset":"dejavusans","legend.frameon":False,"legend.fontsize":9})
    navy,red,teal,grey,gold="#192f45","#b74329","#087a80","#718190","#bd780d"
    fig,axes=plt.subplots(2,2,figsize=(12.7,8.45))
    fig.subplots_adjust(left=.084,right=.97,bottom=.113,top=.851,wspace=.275,hspace=.52)
    fig.text(.05,.947,"Thermal superradiance in the Dicke–Ising chain",color=navy,
             weight="bold",fontsize=19)
    fig.text(.05,.907,r"Equilibrium   /   $J=-0.2$    $\omega=1$    $\hbar=k_\mathrm{B}=1$"
             "      •      Density jump P and latent heat Q per spin",color=grey,fontsize=11)
    titles=("A    Normal-state boundary","B    Two different maxima",
            "C    Absolute signal at coexistence","D    Size bounds for two thermal means")
    for ax,title in zip(axes.flat,titles,strict=True):
        ax.set_title(title,fontweight="bold",fontsize=12,color=navy,loc="left",pad=12)
        ax.grid(axis="y",color="#e4eaf0",lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(length=3)
    a,b,c,d=axes.flat
    for idx,(z,w,cold,color) in enumerate(zip(data["curves"]["rows"],data["window"]["sections"],
            data["cold"]["cases"],(teal,red),strict=True)):
        g0=avg(cold["values"]["g"])
        first=np.array([[avg(v) for v in row] for row in z["first"]])
        cont=np.array([[avg(v) for v in row] for row in z["continuous"]])
        label=r"$\Delta="+z["delta"]+"$"
        a.plot([0,.06],[g0,g0],lw=3,color=color,alpha=.55)
        a.plot(*first[:,:2].T,color=color,lw=2.6,label=label)
        a.plot(*cont.T,color=color,lw=1.9,ls="--")
        a.scatter(*cont[0],s=46,ec="white",lw=.9,c=color,zorder=4)
        stat=data["peaks9"]["cases"][idx]["stations"]
        if idx==0:
            w85=data["trade9"]["cases"][0]["windows"][".85"]
            b.axvspan(*[avg(w85[k]["T"]) for k in ("start","end")],color="#efe2bd",alpha=.75)
            for j,(k,col) in enumerate((("P",teal),("Q",red))):
                b.plot(first[:,0],first[:,2+j]/avg(stat[k][k]),color=col,lw=2.25,
                       label=k+" / "+k+" max")
                b.scatter(avg(stat[k]["T"]),1,c=col,s=46,ec="white",zorder=4)
            joint=stat["joint"]
            spot=(avg(joint["T"]),avg(joint["fraction"]))
            b.scatter(*spot,c=navy,ec="white",s=46,zorder=4)
            b.annotate("89.56%",spot,xytext=(.148,.70),ha="left",color=navy,
                       arrowprops=dict(arrowstyle="-",color=navy,lw=.8))
            b.text(.114,.15,"Shading: both ≥ 85%",fontsize=9,color=gold)
        c.plot(first[:,2]*1e3,first[:,3]*1e6,lw=2.15,color=color,label=label)
        for k,marker in zip(("P","Q","joint"),("o","s","D"),strict=True):
            c.scatter(1e3*avg(stat[k]["P"]),1e6*avg(stat[k]["Q"]),s=55,
                      marker=marker,ec="white",lw=1,c=color if k!="joint" else navy,zorder=4)
        for j,k in enumerate(("P","joint","Q")):
            r=data["cold_variance"]["cases"][idx]["stations"][k]
            y=5-(3*idx+j)
            l,h=r["min_N"],r["mean_N"]
            d.plot([l,h],[y,y],color=color,alpha=.7,lw=1.5)
            d.scatter([l],[y],s=40,edgecolors=color,color="white",lw=1.8,zorder=3,
                      label="Necessary" if not idx+j else None)
            d.scatter([h],[y],s=46,c=color,marker="s",zorder=3,
                      label="Sufficient" if not idx+j else None)
    a.legend(loc="lower left",handlelength=1.6)
    a.set(xlim=(0,.38),ylim=(.54425,.5487),xlabel="Temperature T",ylabel=r"Coupling $g_c$")
    a.yaxis.set_major_formatter(StrMethodFormatter("{x:.4f}"))
    a.text(.007,.54824,"Solid   first order      Dashed   continuous",color=navy,fontsize=9)
    a.text(.006,.54669,"Normal",fontsize=10,color=grey)
    a.text(.232,.54727,"Superradiant",fontsize=10,color=grey)
    b.set(xlabel=r"Temperature T at $\Delta=0.3985$",ylabel="Fraction of own maximum",
          xlim=(.113,.1595),ylim=(0,1.08))
    b.legend(loc="lower left",ncol=2,handlelength=1.55)
    c.set(xlabel=r"Coherent photon density jump   $10^3 P$",
          ylabel=r"Latent heat   $10^6 Q$",xlim=(-.025,1.04),ylim=(-.06,2.68))
    c.legend(loc="upper left")
    c.text(.047,1.55,"●   P maximum\n■   Q maximum\n◆   Balanced point",color=navy,
           fontsize=9,linespacing=1.55)
    d.set_xscale("log")
    d.set(xlim=(3e9,4e13),ylim=(-.68,6.38),xlabel="Number of spins N")
    d.set_yticks(range(5,-1,-1),[s+"   "+k for s in (".3985",".3995") for k in ("P","Bal.","Q")])
    d.legend(loc="upper left",ncol=2,handlelength=1.2,borderaxespad=.1)
    fig.text(.05,.026,"A   Dots mark changes of order. Below T = 0.06 the cold enclosure is shown at plot scale."
             "    D   Fixed g, exact means, 5% error. Each setting uses its own temperature offset.",
             fontsize=8.6,color=grey)
    image=dest.with_suffix(".png")
    demand(not image.exists(),"image already exists")
    image.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(image,dpi=143,facecolor="white")
    plt.close(fig)
    return dict(**provenance(("strong_plot","scale_field","upper_join","global_report"),paths),
                image=image.name,sha256=sha(image),matplotlib=mpl.__version__,numpy=np.__version__,
                samples_order=9,passed=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.output))
