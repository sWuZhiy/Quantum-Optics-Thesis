"""Plot analytic field and path enclosures separately from the finite-size approximation."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ft_tc_global_report import ROOT, write, sha
from ft_tc_scale_field import provenance

SRC = ROOT/"results/runs/2027-01-02-ft-tc-return"


def envelope(data):
    # Integrate each lower and upper derivative starting at the zero bracket.
    x = np.linspace(.398,.4,401)
    bounds = []
    for anchor in data["crossing"]["delta"]:
        y = np.zeros((2,len(x)))
        for r in data["cells"]:
            lo,hi = map(float,r["delta"])
            steps = np.clip(x,lo,hi)-np.clip(float(anchor),lo,hi)
            p,q = np.outer(np.array(r["dH"],float),steps)
            y += np.array([np.minimum(p,q),np.maximum(p,q)])
        bounds.extend(y)
    return (x-.398)*1000,1e6*np.min(bounds,axis=0),1e6*np.max(bounds,axis=0)


def draw(out):
    files = [SRC/(k+".json") for k in ("mechanism/crossing","field/ramp","size/modes")]
    docs = [json.loads(k.read_bytes()) for k in files]
    if not all(a["passed"] for a in docs):
        raise ValueError("unchecked inputs")
    info = provenance(("return_plot","scale_field","global_report"),files)
    ink,teal,rust = "#173149","#00796f","#b54f2a"
    plt.rcParams.update({"font.size":10.8, "text.color":ink, "axes.labelcolor":ink,
                         "axes.spines.top":False, "axes.spines.right":False,
                         "axes.edgecolor":"#b1c5ce","xtick.color":ink,"ytick.color":ink})
    fig,(a,b,c) = plt.subplots(1,3,figsize=(14,4.45),layout="constrained")
    for ax in (a,b,c):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e2eaf0")
    x,lo,hi = envelope(docs[0])
    a.set_title("a   Gain at the heat peak",loc="left",weight="bold",pad=13)
    a.axhline(0,color=ink,lw=1)
    a.fill_between(x,lo,hi,facecolor="#89c8be",edgecolor=teal,lw=1.1)
    root = np.mean(np.array(docs[0]["crossing"]["delta"],float))
    z = (root-.398)*1000
    a.scatter([z],[0],color=rust,zorder=5,s=28)
    a.annotate(r"$\Delta_Q\approx$ "+f"{root:.7f}",xy=(z,0),xytext=(.06,70),
               arrowprops={"arrowstyle":"->","color":ink})
    a.set(xlabel=r"$10^3(\Delta-0.398)$",ylabel=r"$10^6\,[P(T_Q)-P_0]$",
          xticks=[0,.5,1,1.5,2],xlim=(-.04,2.06))
    a.text(.03,.95,"Infinite chain",transform=a.transAxes,va="top",color=teal)
    b.set_title("b   Rate that cancels the slope",loc="left",weight="bold",pad=13)
    data = docs[1]["markers"]
    xs = np.array([float(k["delta"]) for k in data])
    lo,hi = 100*np.array([k["eta"] for k in data],float).T
    b.errorbar(xs,(lo+hi)/2,yerr=(hi-lo)/2,fmt="o",color=teal,capsize=5,lw=2)
    b.axhline(99,color=rust,ls="--",lw=1.4)
    b.text(.3933,99.035,"99% tracking",color=rust,fontsize=10)
    b.set(xlabel=r"Longitudinal field $\Delta$",ylabel=r"Threshold $\eta_*$ (%)",
          xticks=[.39,.392,.394,.395],xlim=(.3896,.3954),ylim=(98.75,99.78))
    b.text(.03,.95,r"Infinite chain at $T_0$",transform=b.transAxes,va="top",color=teal)
    c.set_title("c   Median readout at finite size",loc="left",weight="bold",pad=13)
    r = next(y for y in docs[2]["records"] if y["T"]==.125 and y["order"]==40)
    n,y = zip(*[(v["N"],v["med_excess"]*1e6) for v in r["rows"] if 1e7<=v["N"]<=1e9])
    c.axhline(0,lw=1,color=ink)
    c.semilogx(n,y,"o-",color=rust,ms=4)
    c.axhline((r["P"]-docs[2]["P0"])*1e6,ls="--",lw=1.3,color=teal)
    c.annotate(r"$N\approx 3.10\times10^7$",xy=(r["roots"][0],0),xytext=(5.3e7,-120),
               arrowprops={"arrowstyle":"->","color":ink})
    c.set(xlabel="Number of spins "+r"$N$",ylabel=r"$10^6\,(m_N-P_0)$",ylim=(-375,210))
    c.text(.03,.95,r"Gaussian estimate, $\Delta=.39,\ T=.125$",transform=c.transAxes,
           color=rust,va="top",fontsize=10)
    c.text(5e7,-310,"Bulk gain (dashed)",color=teal,fontsize=10)
    out.mkdir(parents=True,exist_ok=False)
    image = out/"return.png"
    fig.savefig(image,dpi=155)
    plt.close(fig)
    write(out/"record.json",dict(**info,passed=True,matplotlib=matplotlib.__version__,
          numpy=np.__version__,image=image.name,sha256=sha(image),
          scope="Illustration. Last panel is a numerical Gaussian estimate only."))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",required=True,type=Path)
    draw(p.parse_args().output)
