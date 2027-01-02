"""Plot two distinct temperature choices using saved infinite-chain enclosures."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ft_tc_global_report import ROOT, sha, write
from ft_tc_scale_field import provenance

BASE = ROOT / "results/runs/2027-01-02-ft-tc-excess/near"


def draw(output):
    files = [BASE / name for name in ("optimum.json", "drift.json")]
    names = ("excess_plot", "scale_field", "global_report")
    meta = provenance(names, files)
    opt, drift = [json.loads(f.read_bytes()) for f in files]
    if not (opt["passed"] and drift["passed"]):
        raise ValueError("unverified input")
    rows = {r["delta"]: r for r in opt["rows"]}
    cap = drift["crossing"]["checks"][0]
    if cap["delta"] != ["0.397992", "0.397993"]:
        raise ValueError("slope domain changed")
    # Intersect the two one-sided mean-value enclosures. Floating point only
    # renders the picture. The source bounds and signs are in the two JSONs.
    x = np.linspace(2, 3, 501)
    slope = np.array(cap["dExcess"], float) * 1000
    left, right = [np.array(rows[d]["excess"], float)*1e9 for d in cap["delta"]]
    lo = np.maximum(left[0]+(x-2)*slope[0], right[0]+(x-3)*slope[1])
    hi = np.minimum(left[1]+(x-2)*slope[1], right[1]+(x-3)*slope[0])
    if not (np.all(lo <= hi) and left[1] < 0 < right[0]):
        raise ValueError("inconsistent reversal")
    ink, sky, gold = "#162f43", "#017875", "#b55426"
    plt.rcParams.update({"font.size": 11, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink, "axes.edgecolor": "#bed0da",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.35), layout="constrained")
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e2eaf0")
        ax.axhline(0, lw=1.2, color=ink)
    a.set_title("a    Thermal gain changes sign", loc="left", weight="bold", pad=12)
    a.fill_between(x, lo, hi, color=gold, alpha=.85, linewidth=.9)
    a.errorbar([2, 3], [left.mean(), right.mean()], yerr=[np.ptp(left)/2, np.ptp(right)/2],
               fmt="o", color=gold)
    zero = (np.mean(np.array(drift["crossing"]["delta"], float))-.39799)*1e6
    a.scatter([zero], [0], color=ink, s=34, zorder=5)
    a.annotate(r"$\Delta \simeq$ "+f"{.39799+zero*1e-6:.8f}", xy=(zero, 0),
               xytext=(2.17, 5), arrowprops={"arrowstyle": "->", "color": ink})
    a.text(2.05, -68, f"{left.mean():.1f}", color=gold)
    a.text(2.87, 10, f"+{right.mean():.1f}", color=gold)
    a.set(xlabel=r"Longitudinal field   $10^6(\Delta-0.39799)$",
          ylabel=r"$10^9\,[P(T_j)-P_0]$", ylim=(-72, 16), xlim=(1.97, 3.05))
    b.set_title("b    What each choice retains", loc="left", weight="bold", pad=12)
    ds = ["0.3975", "0.39775", "0.398"]
    for key, color, shift, label in (("fraction", gold, -.19, r"Balance $P$ and $Q$"),
                                     ("retained", sky, .19, r"Balance $P-P_0$ and $Q$")):
        y = [100*np.mean(np.array(rows[d][key], float)) for d in ds]
        bars = b.bar(np.arange(3)+shift, y, width=.34, color=color, label=label)
        b.bar_label(bars, labels=[f"{v:.1f}%" for v in y], padding=4, fontsize=10)
    b.set_xticks(range(3), ds)
    b.set(xlabel=r"Longitudinal field   $\Delta$", ylim=(-44, 100),
          ylabel=r"Thermal gain / peak thermal gain (%)")
    b.legend(ncols=2, loc="upper center", fontsize=10, frameon=False)
    output.mkdir(parents=True, exist_ok=False)
    image = output / "excess.png"
    fig.savefig(image, dpi=160)
    plt.close(fig)
    if meta != provenance(names, files):
        raise RuntimeError("input drift")
    write(output / "record.json", dict(**meta, passed=True, image=image.name, sha256=sha(image),
          matplotlib=matplotlib.__version__, numpy=np.__version__,
          scope="Visualization only. Panel a shows a derivative enclosure, panel b midpoints."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    draw(parser.parse_args().output)
