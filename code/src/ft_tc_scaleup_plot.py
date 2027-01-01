"""Finite-size planning, read from saved estimates and outward enclosures."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from ft_tc_global_report import write, sha
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_open_trace import demand


def run(folder, out):
    paths = [folder/name for name in ("thermal/mixture.json", "thermal/screen.json",
                                      "thermal/exclude.json", "bound/means.json")]
    m, s, left, right = map(verified, paths)
    values = m["cases"]
    original = values["0.3985"]["joint"]["windows"]["original"]
    case = next(v for v in right["cases"] if v["delta"] == "0.3985")
    design = case["stations"]["joint"]["exact"]["designs"][0]
    demand(float(design["tau"]) == original["tau"], "window")
    a, b = left["min_N"]/1e9, design["best"]["N"]/1e9
    c = original["threshold"]["N"]/1e9
    demand(a < c < b, "crossing outside enclosures")
    labels = [k for k,v in s["cases"].items() if k in values or "cost" in v]
    def N(label, key):
        line = values[label]["joint"] if label in values else s["cases"][label]["cost"]
        return line["windows"][key]["threshold"]["N"]
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.labelpad": 6,
                         "axes.titlelocation": "left", "text.color": "#193748",
                         "axes.labelcolor": "#193748", "axes.titleweight": "bold"})
    fig, axs = plt.subplots(1, 3, figsize=(14.6, 4.95))
    fig.subplots_adjust(left=.065, bottom=.245, top=.78, right=.984, wspace=.34)
    fig.text(.043, .91, "Reading both jumps at coexistence", size=17, weight="bold")
    fig.text(.043, .844, "Panels A and B use a 5% tolerance for both mean contrasts. "
             "Panel C tests whether a peak rises measurably above competing values.", size=11)
    blue, orange, teal = "#155d91", "#c05124", "#008473"
    for ax in axs:
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
    ax = axs[0]
    ax.set_title(r"A   $\Delta=0.3985$   |   original window", fontsize=11, pad=9)
    ax.axvspan(a, b, color=teal, alpha=.11)
    ax.axhline(.95, ls=":", color="grey")
    ax.axvline(c, ls="--", lw=1.1, color=orange)
    x = [row["N"]/1e9 for row in original["scan"]]
    y = [min(row["ratio"]) for row in original["scan"]]
    ax.plot(x,y,color=blue, lw=2, marker=".", ms=4)
    ax.scatter(c,.95,s=30, color=orange, zorder=4)
    ax.text(c+2,.855,f"Estimate\n{c:.2f} billion",color=orange, weight="bold")
    ax.text((a+b)/2,.695,"Unresolved\ninterval",ha="center",color=teal)
    ax.set(xlim=(16,78), ylim=(.56,1.046), xlabel="Physical size N (billions)",
           ylabel="Smaller recovered fraction")
    ax.set_xticks([20,30,42.8,53,63.66,75], ["20","30","42.8","53","63.66","75"])
    ax = axs[1]
    ax.set_title("B   Estimated size at matched bias", fontsize=11, pad=9)
    for key,style,name,col in (("one","o-","1% window bias",blue),("four","s--","4% window bias",teal)):
        ax.semilogy(range(len(labels)),[N(k,key) for k in labels],style,label=name,color=col,ms=5)
    ax.set_xticks(range(len(labels)), [k[1:] for k in labels], rotation=32)
    ax.set(xlabel=r"Longitudinal field $\Delta$", ylabel="Estimated N")
    ax.legend(loc="upper left",frameon=False)
    ax = axs[2]
    ax.set_title("C   Resolving two distinct maxima", fontsize=11, pad=9)
    limits = [s["cases"][k]["range"][0]*100 for k in labels]
    ax.semilogy(range(len(labels)),limits,"o-",color=teal,ms=5)
    ax.axhline(1., ls="--", color=orange, lw=1.2)
    ax.text(.15,1.28,"1% per reading",color=orange)
    ax.annotate("1.11%", (3,limits[3]),xytext=(8,-20),textcoords="offset points",color=teal)
    ax.set_xticks(range(len(labels)), [k[1:] for k in labels], rotation=32)
    ax.set(xlabel=r"Longitudinal field $\Delta$", ylabel="Error ceiling per reading (%)")
    fig.text(.043,.04,"A  Shading spans the necessary and sufficient bounds.     "
             "B  Each field has its own temperature window.     C  Three pairwise comparisons, no detector model.",
             color="#45606c",size=10)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return dict(**provenance(("scaleup_plot","global_report","scale_field","upper_join","open_trace"),paths),
                passed=True, figures={out.name:sha(out)})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    img = args.output.with_name("sizes.png")
    if args.output.exists() or img.exists():
        raise FileExistsError("Output already exists")
    img.parent.mkdir(parents=True, exist_ok=True)
    write(args.output, run(args.input.resolve(),img))
