"""Reproducible summary of global, spectral and finite-size evidence. No fitted curves."""
import argparse
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

from ft_tc_scale_field import provenance
from ft_tc_global_report import ROOT, write, sha

DATA = ROOT/"results/runs/2027-01-02-ft-tc-descent"
CODE = ("scale_field","global_report","descent_plot")
INPUT = ["field/windows","field/cover","field/sharp","frost/proof",
         "tangent/dispersion","check/calibrated","vote/votes"]


def draw(folder):
    source = [DATA/(v+".json") for v in INPUT]
    docs = [json.loads(v.read_bytes()) for v in source]
    meta = provenance(CODE,source)
    if not all(a["passed"] for a in docs):
        raise ValueError("incomplete evidence")
    ink,blue,red,sub,grey = "#133549","#007773","#B04425","#435E6D","#84969F"
    plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"dejavusans",
       "text.color":ink,"axes.labelcolor":ink,"axes.spines.right":False,"axes.spines.top":False,
       "axes.edgecolor":"#C6D0D2","axes.titleweight":"bold","axes.titlepad":15,"axes.labelpad":7,
       "xtick.color":sub,"ytick.color":sub,"axes.titlesize":14,"font.size":11,"axes.axisbelow":True})
    fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(13,9.4))
    fig.subplots_adjust(top=.84,bottom=.113,left=.088,right=.975,hspace=.49,wspace=.245)
    fig.text(.043,.948,"Thermal reversal in the equilibrium Dicke–Ising chain",
             fontsize=20,weight="bold")
    fig.text(.044,.912,r"$J=-0.2,\ \omega=1$     •     Coexistence retuned at each temperature"
             "     •     Photon-density jump relative to zero temperature",fontsize=11.5,color=sub)
    for ax in (a,b,c,d):
        ax.grid(axis="y",color="#DFE7EB",lw=.7)
        ax.tick_params(length=0,pad=5)
    a.set_title("A   Two fixed thermal windows",loc="left")
    x,y1,y2 = [],[],[]
    for r in docs[0]["rows"]:
        x.extend(map(float,r["delta"]))
        for k,m in (("early",y1),("late",y2)):
            m.extend([[float(z)*1e6 for z in r[k]]]*2)
    for side,col in [(y1,blue),(y2,red)]:
        z = np.array(side).T
        a.fill_between(x,z[0],z[1],color=col,alpha=.48)
        a.plot(x,z[0],lw=.6,color=col)
        a.plot(x,z[1],lw=.6,color=col)
    a.axhline(0,color=ink,lw=1)
    a.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"$10^6\,[P(T)-P(0)]$",
          xlim=(.38,.398),ylim=(-700,265),xticks=[.38,.385,.39,.395,.398])
    a.text(.381,185,r"$T=0.12\pm0.0001$",color=blue)
    a.text(.381,-400,r"$T=0.15\pm0.0001$",color=red)
    a.text(.3975,-160,"Infinite-chain bounds",ha="right",color=sub,fontsize=10)
    b.set_title("B   Activation near the spectral threshold",loc="left")
    rows = [p["prediction"] for p in docs[4]["rows"] if p["prediction"]["D"]==12]
    t,h = np.array([[v["delta"],-v["log10_K"]] for v in rows]).T
    b.set_yscale("log")
    b.scatter(t,h,s=59,color=blue,zorder=4,edgecolors="white")
    b.set(xlim=(.146,.177),ylim=(5,65000),xticks=[.15,.16,.17],
          xlabel=r"Longitudinal field $\Delta$",ylabel=r"Suppression $-\log_{10}[P(T_p)-P(0)]$")
    b.yaxis.set_major_formatter(FuncFormatter(lambda value,pos:f"{value:,.0f}"))
    for xx,yy in zip(t,h):
        b.annotate(f"{yy:,.1f}" if yy<100 else f"{yy:,.0f}",(xx,yy),
                   xytext=((-8,2) if xx>.173 else (9,-4)),textcoords="offset points",
                   ha="right" if xx>.173 else "left",color=blue,fontsize=10)
    b.text(.1758,18600,"Dilute band estimate",ha="right",color=sub,fontsize=10)
    b.text(.1758,8000,r"Uniform MPS, $\chi=12$",ha="right",color=sub,fontsize=10)
    c.set_title("C   Two-size readout can reverse the sign",loc="left")
    c.axvline(0,color=ink,lw=1,ymax=.81)
    z = [p for p in docs[5]["records"] if p["ratio"]==.50 and p["K"] in (1400000,1700000)]
    z.sort(key=lambda x:x["K"])
    for y,v in zip([1,0],z,strict=True):
        channel = v["pair"][0]["settings"]
        for i in (2,0):
            l,r = np.array(channel[i]["contrast"])*1e6
            c.plot([l,r],[y,y],lw=4 if i==0 else 12,
                   color=(red if y else blue) if i==0 else "#CAD7DE",solid_capstyle="butt")
    c.set(yticks=[1,0],yticklabels=["70 / 140","85 / 170"],ylim=(-.85,1.88),
          ylabel=r"$N,\ K$  ($10^4$ spins)",xlabel=r"$10^6\,\widehat{E}_{N,K}$   (conditional numerical ranges)")
    c.text(-133,1.56,r"$\Delta=0.38,\ T=0.12$    •    True increment positive",fontsize=10,color=sub)
    for l,r,color,w in ((-128,-104,ink,4),(32,56,"#CAD7DE",11)):
        c.plot([l,r],[-.57]*2,lw=w,color=color)
    c.text(-94,-.57,"Ideal gain",va="center",fontsize=10)
    c.text(70,-.57,"±0.1% gain",va="center",fontsize=10)
    c.set_xlim(-140,230)
    d.set_title("D   Cost of classifying two known states",loc="left")
    cases = docs[6]["cases"]
    x = np.array([int(k[5:]) for k,v in cases.items() if k.startswith("pair-") and v["certified"]])
    y = [sum(cases[f"pair-{n}"]["shots"]) for n in x]
    d.set_yscale("log")
    d.scatter(x,y,color=blue,s=60,zorder=3,edgecolor="white")
    d.set(xlim=(222,745),ylim=(200,1e8),xticks=[260,400,600,700],
          xlabel="Spins per preparation (thousands)",ylabel="Total independent preparations")
    d.text(727,2.7e7,r"$\Delta=0.38,\ T=0.125,\ 0.195$",ha="right",fontsize=10,color=sub)
    for xx,yy in zip(x,y):
        if xx not in [260,400,700]:
            continue
        d.annotate(f"{yy:,}",(xx,yy),xytext=(9,-5) if xx<700 else (-9,0),
                   textcoords="offset points",ha="left" if xx<700 else "right",color=blue,fontsize=10)
    fig.text(.048,.028,r"D    Joint 99% target, $|\delta g|\leq 10^{-10}$, gain within 0.1%. "
             "The 400k rule misclassifies a third state at T = 0.15.",color=sub,fontsize=10.5)
    folder.mkdir(exist_ok=False,parents=True)
    image = folder/"summary.png"
    fig.savefig(image,dpi=148)
    plt.close(fig)
    if meta!=provenance(CODE,source):
        raise ArithmeticError("input changed")
    write(folder/"record.json",dict(**meta,passed=True,matplotlib=matplotlib.__version__,
          numpy=np.__version__,image=image.name,sha256=sha(image),
          scope="Different evidence per panel. Spectral and median estimates are conditional."))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    draw(ap.parse_args().output)
