"""Reproduce the two definitions of optical retention at coexistence."""
import argparse
from pathlib import Path
import json
from hashlib import sha256

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter
from scipy.interpolate import PchipInterpolator
import scipy

from ft_tc_review_minors import ROOT, require, provenance, save

FOLDER = ROOT/"results/runs/2027-01-02-ft-tc-review/peaks"
BLUE, RED, TEAL, INK = "#215FA5", "#BD4929", "#057970", "#17364D"


def plot(out):
    files = [FOLDER/(k+".json") for k in ("open","periodic","baseline")]
    tab, periodic, baseline = (json.loads(p.read_bytes()) for p in files)
    require(all(v["passed"] for v in (tab,periodic,baseline)), "inputs")
    series = sorted((float(r["delta"]),r["results"][-1]) for r in tab["rows"])
    d,v = series[-1]
    require(d==.398, "anchor")
    cfg = {"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,
           "axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":"#A3B7C5",
           "axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,
           "text.color":INK,"axes.titlecolor":INK,"axes.titleweight":"bold",
           "legend.frameon":False,"svg.hashsalt":"fttc-optical"}
    plt.rcParams.update(cfg)
    fig, (a,b) = plt.subplots(1,2,figsize=(13,5.85))
    fig.subplots_adjust(left=.066,right=.976,bottom=.232,top=.775,wspace=.22)
    fig.text(.031,.929,"Which part of the photon jump should be retained?",weight="bold",size=19)
    fig.text(.032,.868,"Equilibrium Dicke–Ising chain   /   coupling set to coexistence at each temperature",size=12)
    a.set_title(r"a    Two choices at $\Delta=0.398$",loc="left",pad=14)
    b.set_title("b    Best joint retention",loc="left",pad=14)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#DEE7EC")
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
        ax.tick_params(axis="both",length=0,pad=6)
        ax.set_yticks(np.arange(0,1.01,.25))
        ax.set_ylim(-.06,1.09)
    profile = sorted([*v["curve"], v["joint"], v["lift"], *v["peaks"].values()],
                     key=lambda r:r["T"])
    y = np.array([[p[k] for k in ("T","P","Q")] for p in profile]).T
    t = np.linspace(.120,.15,600)
    p,q = (PchipInterpolator(y[0],col)(t) for col in y[1:])
    a.plot(t,p/v["peak_P"],lw=2.4,c=BLUE,label=r"Jump $P/P_m$")
    a.plot(t,(p-v["P0"])/v["increase"],lw=2.4,c=TEAL,label=r"Excess $(P-P_0)/(P_m-P_0)$")
    a.plot(t,q/v["peak_Q"],lw=2.4,c=RED,label=r"Heat $Q/Q_m$")
    a.set_xlim(.12,.15)
    a.set_xticks([.12,.13,.14,.15])
    a.set_xlabel("Temperature $T$")
    a.legend(loc="lower left",bbox_to_anchor=(-.01,0),fontsize=9.5,facecolor="white",
             frameon=True,framealpha=.94,edgecolor="none")
    proofs = baseline["anchor"]
    for key,col,pair,offset in (("joint",BLUE,proofs["joint_absolute"],(12,-30)),
                                ("lift",TEAL,proofs["maximum_thermal"]["B"],(-38,-34))):
        text = f"{float(pair[0]):.1%}"
        require(text==f"{float(pair[1]):.1%}","rounding")
        u,w = v[key]["T"],v[key]["fraction"]
        a.scatter(u,w,s=76,c=col,ec="white",lw=1.25,zorder=5)
        a.annotate(text,(u,w),xytext=offset,textcoords="offset points",
                   color=col,weight="bold",arrowprops={"arrowstyle":"-","color":col})
    ds = [u for u,_ in series]
    for key,col,marker,name in (("joint",BLUE,"o","Jump and heat"),("lift",TEAL,"s","Excess and heat")):
        ys = [v[key]["fraction"] for _,v in series]
        b.plot(ds,ys,c=col,lw=1.5,label=name,marker=marker,mec="white",ms=8)
    rings = [(float(r["delta"]),r["levels"][0]["ratio"]) for r in periodic["rows"]]
    b.scatter(*zip(*rings),s=11,c="white",marker="x",zorder=4)
    b.set_xlabel(r"Longitudinal field $\Delta$")
    b.set_xlim(.348,.400)
    b.set_xticks([.35,.36,.37,.38,.39,.398])
    b.set_xticklabels(["0.35","0.36","0.37","0.38","0.39","0.398"])
    b.legend(loc="upper left",bbox_to_anchor=(0,.76),fontsize=10)
    fig.text(.032,.086,"Curves and points use open-chain pressure differences. Lines guide the eye. "
             "The two percentages in panel a are checked in the infinite chain.",size=10)
    fig.text(.032,.043,"The reference P₀ is the zero-temperature coexistence jump. "
             "White crosses show periodic-chain checks at six fields.",size=10)
    out.mkdir(exist_ok=False,parents=True)
    path = out/"retention.png"
    fig.savefig(path,dpi=150)
    plt.close(fig)
    save(out/"record.json",dict(**provenance(Path(__file__).resolve(),*files),
         passed=True,matplotlib=matplotlib.__version__,scipy=scipy.__version__,numpy=np.__version__,
         image=path.name,sha256=sha256(path.read_bytes()).hexdigest(),
         scope="Display only. Numerical curves and two rounded interval checks."))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    plot(cli.parse_args().output)
