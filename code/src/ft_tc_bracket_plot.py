"""Plot the (T, Delta) tricritical-line brackets from the five-Delta summary."""
import csv
import json
from pathlib import Path

from ft_tc_main_slice import sha256
from ft_tc_sextic_infinite import infinite_coefficients

J = -0.2
OUT = Path("results/runs/2026-12-18-ft-tc-bracket-summary")


def t_upper(delta):
    lo, hi = 0.05, 0.35
    flo = infinite_coefficients(lo, J, delta)["a4"]
    fhi = infinite_coefficients(hi, J, delta)["a4"]
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        fm = infinite_coefficients(mid, J, delta)["a4"]
        if (fm > 0) == (fhi > 0):
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def main():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    rows = list(csv.DictReader((OUT / "summary.csv").open(encoding="utf-8")))
    deltas = [float(r["Delta"]) for r in rows]
    grid = [0.15 + i * (0.40 - 0.15) / 20 for i in range(21)]
    curve = [t_upper(d) for d in grid]
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    ax.plot(grid, curve, "-", color="#16314b", lw=1.8, label=r"zero-field $a_4(T,\Delta)=0$")
    for r in rows:
        d = float(r["Delta"]); tl = float(r["T_low_first_order"]); th = float(r["T_high_continuous"])
        tu = float(r["T_upper_zero_field"])
        ax.plot([d, d], [tl, th], color="#b8452b", lw=4.5, solid_capstyle="butt")
        ax.plot(d, tu, "o", color="#bc7800", ms=7, mec="white", mew=1.2)
    ax.plot([], [], color="#b8452b", lw=4.5, label="bracket [first-order, continuous]")
    ax.plot([], [], "o", color="#bc7800", ms=7, label=r"$T_{\mathrm{upper}}$ from $a_4$")
    ax.set_xlabel(r"$\Delta$"); ax.set_ylabel(r"$T$")
    ax.set_xlim(0.15, 0.41)
    ax.grid(alpha=.25)
    ax.legend(frameon=False, fontsize=9)
    ax.set_title(r"FT-TC tricritical line: five $\Delta$ brackets ($J=-0.2,\omega=1$)", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(OUT / "tricritical_line.png", dpi=160)
    print("wrote", OUT / "tricritical_line.png")


if __name__ == "__main__":
    main()
