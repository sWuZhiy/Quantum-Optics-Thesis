"""Research diagnostic, not a certified phase diagram."""
import argparse
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from ft_tc_threshold_corridor import read_band,fit,BPATH,OUT,CODE as CC
from ft_tc_threshold_subleading import CODE as SS
from ft_tc_global_report import ROOT,sha,write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance

CODE=tuple(dict.fromkeys((*SS,*CC,"threshold_plot")))
BLUE="#086372"
WARM="#b34b1c"
INK="#193449"
LIGHT="#dfe9ef"


def draw(path):
    files=[BPATH,OUT/"band/laplace.json",OUT/"band/subleading.json",
           OUT/"transfer/thermal.json",OUT/"transfer/insertions.json"]
    info=provenance(CODE,files)
    rows=[json.loads(q.read_bytes()) for q in files]
    for q in rows:
        demand(q['passed'] and all(sha(ROOT/n)==s for n,s in q["hashes"].items()),"input drift")
    _,v,h,a,b=rows
    center=v["center"]
    lim=v["limits"][-1]
    mpl.rcParams.update({"font.size":10,"axes.labelcolor":INK,"text.color":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":INK,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.titlepad":9})
    fig,axes=plt.subplots(2,2,figsize=(11.8,7.9))
    fig.subplots_adjust(left=.088,right=.975,bottom=.118,top=.84,hspace=.63,wspace=.27)
    fig.text(.04,.944,"Where does the thermal increase of the photon jump disappear?",
             weight="bold",size=17)
    fig.text(.04,.900,"Equilibrium chain    /    J = −0.2,  ω = 1    /    "
             "The low-temperature estimate assumes an isolated quadratic band.",color=BLUE,size=11)
    def label(ax,t,x,y):
        ax.set_title(t,loc="left",weight="bold",fontsize=12)
        ax.set_xlabel(x)
        ax.set_ylabel(y)
        ax.grid(axis="y",c=LIGHT,zorder=0,lw=.85)
    ax=axes[0,0]
    label(ax,"A    Gap response at zero-T coexistence",r"Longitudinal field  $\Delta$",
          r"$B=-x_0\,\partial_x\Gamma$")
    ax.axhline(0,c=INK,lw=.8)
    for q in read_band():
        u=np.linspace(*q["bounds"],140)
        ax.plot(u,fit(q["steps"][-1]["raw"],"B",q["bounds"])(u),c=BLUE,lw=2.5)
    ax.scatter([center],[0],color=WARM,zorder=3)
    ax.annotate(r"$\Delta_s\simeq0.147693$",xy=(center,0),xytext=(.196,.013),c=WARM,
                arrowprops=dict(arrowstyle="-",color=WARM))
    ax.set_xlim(.132,.388)
    ax=axes[0,1]
    label(ax,"B    Vanishing peak and return temperatures",
          r"Distance  $z=\Delta-\Delta_s$",r"$T/z$")
    pairs=[q for q in v["comparisons"] if q["prediction"]["D"]==12 and q["z"]<.005]
    z=np.array([q["z"] for q in pairs])
    for key,name,c,r in [("tr","Return",BLUE,"r2"),("tp","Peak",WARM,"p2")]:
        y=np.array([q["prediction"][key] for q in pairs])/z
        ax.scatter(z,y,color=c,s=25,label=name,zorder=4)
        ax.plot(z,lim["r1"]+lim[r]*z,c=c,lw=1.4)
    ax.set_xscale("log")
    ax.legend(frameon=False,loc="lower left")
    ax=axes[1,0]
    label(ax,"C    Exponential suppression of the local gain",r"Distance  $z$",
          r"$-\log_{10} K_p$")
    q=[q for q in h["errors"] if q["D"]==12]
    z=np.array([u["z"] for u in q])
    f=lim['A']/z-2.5*np.log(z)-np.log(lim["C"])
    ax.loglog(z,f/np.log(10.),c=WARM,lw=2,label="Asymptotic prediction")
    ax.scatter(z,(f-[r['old_log_error'] for r in q])/np.log(10.),s=29,
               facecolor="white",edgecolor=BLUE,lw=1.7,label="Band integral",zorder=4)
    ax.legend(frameon=False)
    ax=axes[1,1]
    label(ax,"D    Sign error near the resolution limit",
          r"Longitudinal field  $\Delta$",r"Linear response  $\times 10^9$")
    fields=(.175,.19,.2)
    data=np.zeros((3,3))
    for j,d in enumerate(fields):
        rows=next(q for q in b["rows"] if q["d"]==d)["probes"][0]
        rings=next(q for q in a["rows"] if q["d"]==d)["ring"][-1]["values"][2]
        demand(rows["T"]==rings["T"],"temperature")
        data[:,j]=[rows["rows"][2]["linear"],rows["rows"][-1]["linear"],
                   rings["sign"]*10**rings["log10_abs"]]
    ax.axhline(0,c=INK,lw=.85)
    for i,(name,c) in enumerate(zip(("Ritz 12","Ritz 14","Thermal only, 14"),
                                   (WARM,BLUE,"#76afb3"))):
        ax.bar(np.arange(3)+.23*(i-1),data[i]*1.e9,width=.21,color=c,label=name,zorder=4)
    ax.set_xticks(np.arange(3),["0.175","0.190","0.200"])
    ax.legend(frameon=False,loc="upper left",fontsize=9)
    fig.text(.04,.023,"A–C   Variational spectrum and single-band thermodynamics.     "
             "D   Diagnostic at T = 0.029, 0.040, 0.046. Small positive values can be lost at this scale.",
             color=INK,fontsize=9)
    path.parent.mkdir(parents=True,exist_ok=True)
    dest=path.parent/"threshold.png"
    demand(info==provenance(CODE,files) and not dest.exists(),"drift or image")
    fig.savefig(dest,dpi=133)
    plt.close(fig)
    return dict(**info,passed=True,image=dest.name,sha256=sha(dest),mpl=mpl.__version__,
                scope="Research diagnostic. Panel D compares different approximations.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    dest=cli.parse_args().output.resolve()
    write(dest,draw(dest))
