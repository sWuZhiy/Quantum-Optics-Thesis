"""Final candidate figures for the FT-TC thermal-tricriticality stage.

Produces four figures (PDF + PNG) into results/figures/ and a manifest JSON:

  ft-tc-free-energy-displacement      free-energy landscapes at T=.250 and the
                                       equilibrium displacement jump vs T (Delta=.2)
  ft-tc-phase-diagram-delta02          (T, g) diagram of the Delta=.2 main slice
  ft-tc-tricritical-line               seven-Delta bracket line from summary.csv
  ft-tc-convergence-independent        upper-branch size convergence, QMC Trotter
                                       extrapolation, and independent Delta-f check

Run from the repository root:  python code/src/ft_tc_figures.py
"""
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from ft_tc_sextic_infinite import infinite_coefficients
from ft_tc_normal_curvature import normal_curvature

ROOT = Path(__file__).resolve().parents[2]
RUNS = ROOT / "results" / "runs"
OUT = ROOT / "results" / "figures"
J = -0.2
DELTA = 0.2
OMEGA = 1.0
T_STAR = 0.257263616274686
G_STAR = 0.48880204310005765


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def setup_matplotlib():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": "#e6ebef", "grid.linewidth": .7,
        "figure.dpi": 110, "savefig.bbox": "tight",
    })
    return plt


def save(fig, name, plt):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=180)
    plt.close(fig)


def phi_prediction(T):
    c = infinite_coefficients(T, J, DELTA)
    a2, a4, a6 = c["a2"], c["a4"], c["a6"]
    if a4 >= 0 or a6 <= 0:
        return None
    gl = math.sqrt(-OMEGA / (16 * a2))
    hstar = math.sqrt(-a4 / (2 * a6))
    return hstar / (4 * gl)


def load_main_slice():
    """Coexistence displacement on the first-order side (Delta=.2)."""
    cases = [
        ("2026-12-18-ft-tc-transfer-star", "T0.245000.json"),
        ("2026-12-18-ft-tc-transfer-slice", "T0.250000.json"),
        ("2026-12-18-ft-tc-transfer-near", "T0.255000.json"),
        ("2026-12-18-ft-tc-transfer-close", "T0.256500.json"),
        ("2026-12-18-ft-tc-transfer-bracket", "T0.257000.json"),
    ]
    T, g, phi = [], [], []
    for d, f in cases:
        x = read_json(RUNS / d / "run" / f)
        p0 = next(p for p in x["probes"] if p["offset"] == 0)
        T.append(x["T"])
        g.append(x["center"])
        phi.append(p0["tracks"]["fine"]["phi"])
    return np.array(T), np.array(g), np.array(phi)


def fig_free_energy(plt):
    x = read_json(RUNS / "2026-12-18-ft-tc-transfer-slice" / "run" / "T0.250000.json")
    fg = x["scans"]["fine"]["fixed_g"]
    T, _, phi = load_main_slice()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))
    sel = [r for r in fg if r["offset"] in (-5e-6, 0.0, 5e-6)]
    colors = {-5e-6: "#246bad", 0.0: "#222222", 5e-6: "#c04820"}
    for r in sel:
        h = np.array(r["grid"])
        v = np.array(r["values"])
        keep = h <= 0.32
        ax1.plot(h[keep], v[keep] * 1e7, "-", color=colors[r["offset"]], lw=1.9,
                 label=f"{r['offset']*1e6:+.0f}")
        b = r["branch"]
        if b is not None and b.get("h", 0) <= 0.32:
            ax1.plot(b["h"], b["value"] * 1e7, "o", color=colors[r["offset"]],
                     mec="white", ms=7)
    ax1.axhline(0, color="0.45", lw=.8)
    ax1.set(xlabel=r"$h=4g\varphi$", ylabel=r"$D_g(h)\ /\ 10^{-7}$")
    ax1.set_title(r"$T=0.250$, $\Delta=0.2$: free-energy differences", fontsize=11, loc="left")
    ax1.legend(title=r"$10^{6}(g-g_{\rm ref})$", fontsize=8.5, title_fontsize=8.5, frameon=False)
    ax1.set_ylim(-3.2, 2.2)
    ax1.set_xlim(0, 0.32)

    tg = np.linspace(0.245, T_STAR, 50)
    pred = [phi_prediction(t) for t in tg]
    ax2.plot(tg, pred, "-", color="#16314b", lw=1.8,
             label=r"sixth-order prediction $\varphi_\ast(T)$")
    ax2.plot(T, phi, "o", color="#c04820", mec="white", ms=7.5, label="measured coexistence jump")
    ax2.axvline(T_STAR, color="0.45", ls="--", lw=1.0)
    ax2.text(T_STAR - 0.0001, 0.118, r"$T^\ast$", ha="right", va="top", fontsize=10)
    ax2.set(xlabel=r"$T$", ylabel=r"equilibrium displacement $\varphi_{\rm eq}$",
            ylim=(0, 0.135), xlim=(0.2445, 0.2585))
    ax2.set_title(r"$\Delta=0.2$: coexistence displacement jump", fontsize=11, loc="left")
    ax2.legend(frameon=False, fontsize=8.5, loc="upper right")
    save(fig, "ft-tc-free-energy-displacement", plt)
    return dict(inputs=[str(RUNS / "2026-12-18-ft-tc-transfer-slice" / "run" / "T0.250000.json")])


def fig_phase_diagram(plt):
    Ts = np.linspace(0.244, 0.267, 80)
    gl = np.array([normal_curvature(float(t), J, DELTA, OMEGA, 0)["g_local"] for t in Ts])
    Tf, gf, _ = load_main_slice()
    # N=12 finite-ring equal-energy anchors from the main-slice run
    anchors = list(csv.DictReader(
        (RUNS / "2026-12-17-ft-tc-main-slice" / "boundary-anchors.csv").open(encoding="utf-8")))
    a12 = [a for a in anchors if int(a["N"]) == 12 and float(a["T"]) < 0.257]
    cont = []
    for d, f in [("2026-12-18-ft-tc-transfer-bracket", "T0.257500.json"),
                 ("2026-12-18-ft-tc-transfer-close", "T0.258000.json"),
                 ("2026-12-18-ft-tc-transfer-near", "T0.260000.json"),
                 ("2026-12-18-ft-tc-transfer-slice", "T0.265000.json")]:
        c = read_json(RUNS / d / "run" / f)
        cont.append((c["T"], c["g_local"]))
    cont = np.array(cont)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    ax.plot(Ts, gl, "-", color="#16314b", lw=1.8, label=r"infinite-chain local threshold $g_{\rm local}(T)$")
    ax.fill_between(Ts, gl, 0.4897, where=(Ts < T_STAR), color="#f3d9cf", alpha=.55, lw=0)
    ax.fill_between(Ts, 0.4883, gl, color="#e3eef6", alpha=.6, lw=0)
    ax.plot(Tf, gf, "o", color="#c04820", mec="white", ms=7.5,
            label=r"finite-displacement crossing $g_{\rm equal}$ (transfer)")
    ax.plot([float(a["T"]) for a in a12], [float(a["g_equal_grid_minimum"]) for a in a12],
            "x", color="#7a2e16", ms=7, mew=1.5, label=r"$N=12$ equal-energy anchors (ED)")
    ax.plot(cont[:, 0], cont[:, 1], "s", mfc="none", mec="#246bad", ms=8, mew=1.4,
            label=r"continuous-onset anchors (transfer)")
    ax.plot([T_STAR], [G_STAR], "*", color="#8a3d9a", ms=16, mec="white", mew=.8,
            label=r"thermal-tricritical candidate $(T^\ast,g^\ast)$")
    ax.text(0.2475, 0.48905, "normal phase\n" + r"$\varphi=0$", fontsize=9.5, color="#23445c")
    ax.text(0.2475, 0.48955, "first-order crossing\n" + r"($\varphi_{\rm eq}\neq0$)", fontsize=9.5, color="#7a2e16")
    ax.text(0.2612, 0.48840, "continuous\nonset", fontsize=9.5, color="#1d4e78")
    ax.set(xlabel=r"$T$", ylabel=r"coupling $g$", xlim=(0.2445, 0.267),
           ylim=(0.4883, 0.4897))
    ax.set_title(r"$\Delta=0.2$, $J=-0.2$, $\omega=1$: main-slice boundary anchors",
                 fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")
    ax.text(0.004, 0.02, "Anchors only; no interpolated boundary is claimed.",
            transform=ax.transAxes, fontsize=8, color="0.3")
    save(fig, "ft-tc-phase-diagram-delta02", plt)
    return dict(inputs=[str(RUNS / "2026-12-17-ft-tc-main-slice" / "boundary-anchors.csv")])


def fig_tricritical_line(plt):
    rows = list(csv.DictReader(
        (RUNS / "2026-12-18-ft-tc-bracket-summary" / "summary.csv").open(encoding="utf-8")))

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

    grid = [0.15 + i * (0.40 - 0.15) / 20 for i in range(21)]
    curve = [t_upper(d) for d in grid]
    fig, (ax, iax) = plt.subplots(1, 2, figsize=(9.8, 4.3),
                                  gridspec_kw=dict(width_ratios=[2.5, 1]), layout="constrained")
    ax.plot(grid, curve, "-", color="#16314b", lw=1.8,
            label=r"zero-field $a_4(T,\Delta)=0$ (upper branch)")
    for r in rows:
        d = float(r["Delta"]); tl = float(r["T_low_first_order"])
        th = float(r["T_high_continuous"]); tu = float(r["T_upper_zero_field"])
        ax.plot([d, d], [tl, th], color="#b8452b", lw=4.2, solid_capstyle="butt")
        ax.plot(d, tu, "o", color="#bc7800", ms=6.5, mec="white", mew=1.1)
    ax.plot([], [], color="#b8452b", lw=4.2, label="bracket [first-order, continuous]")
    ax.plot([], [], "o", color="#bc7800", ms=6.5, label=r"$T_{\rm upper}$ from $a_4$")
    ax.set(xlabel=r"$\Delta$", ylabel=r"$T$", xlim=(0.145, 0.405), ylim=(0.185, 0.262))
    ax.set_title(r"FT-TC tricritical line: seven $\Delta$ brackets ($J=-0.2,\ \omega=1$)",
                 fontsize=10.5)
    ax.legend(frameon=False, fontsize=8.2, loc="lower left")
    dl = [float(r["Delta"]) for r in rows]
    wd = [(float(r["bracket_width"])) * 1e4 for r in rows]
    iax.bar(dl, wd, width=0.012, color="#b8452b", alpha=.85)
    iax.set_xlabel(r"$\Delta$", fontsize=9)
    iax.set_ylabel(r"bracket width $/10^{-4}$", fontsize=9)
    iax.tick_params(labelsize=8)
    iax.set_title("bracket widths", fontsize=9.5)
    iax.grid(alpha=.25)
    save(fig, "ft-tc-tricritical-line", plt)
    return dict(inputs=[str(RUNS / "2026-12-18-ft-tc-bracket-summary" / "summary.csv")])


def fig_convergence(plt):
    # (a) upper-branch size convergence, numbers from the N=18 run README table
    seq = {
        0.30: dict(N12=0.520033873495015, N14=0.520033884761328,
                   N16=0.520033885565333, N18=0.520033885622842,
                   NLCE=0.520033885623781, signal=2.8417576157790947e-05),
        0.38: dict(N12=0.542204195531959, N14=0.542204195545468,
                   N16=0.542204195544504, N18=0.542204195545220,
                   NLCE=0.542204195544864, signal=3.1583067e-06),
    }
    # (b) QMC Trotter extrapolation (target point Delta=.2, T=.2570, h*)
    ana = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "analysis.json")
    ex = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "exact_trotter_L8.json")
    rows = ana["rows"]
    fit = ana["trotter_fit"]
    # (c) independent Delta-f comparison (per site)
    df = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "df_analysis.json")
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.4, 4.4), layout="constrained")
    for d, color, marker in ((0.30, "#246bad", "o"), (0.38, "#c04820", "s")):
        s = seq[d]
        ns = [12, 14, 16]
        vals = [abs(s[f"N{n}"] - s["N18"]) for n in ns]
        ax1.semilogy(ns, vals, marker + "-", color=color, lw=1.6, ms=6.5,
                     label=rf"$\Delta={d:.2f}$: $|g_{{\rm eq}}(N)-g_{{\rm eq}}(18)|$")
        ax1.semilogy([19.5], [abs(s["NLCE"] - s["N18"])], "D", color=color, ms=6)
        ax1.axhline(s["signal"], ls=":", color=color, lw=1.3)
    ax1.semilogy([], [], "D", color="0.35", ms=6, label="NLCE Aitken vs N=18")
    ax1.semilogy([], [], ls=":", color="0.35", lw=1.3, label=r"signal $g_{\rm local}-g_{\rm eq}(18)$")
    ax1.set(xlabel="ring size $N$", ylabel="coupling difference",
            xlim=(11.2, 20.6), ylim=(2e-14, 1e-4))
    ax1.set_title("(a) upper-branch size convergence", fontsize=10.5, loc="left")
    ax1.legend(frameon=False, fontsize=7.3, loc="lower left")

    x_ex = [1e3 / r["M"] ** 2 for r in ex["rows"]]
    y_ex = [r["est"] for r in ex["rows"]]
    x_q = [1e3 / r["M"] ** 2 for r in rows]
    y_q = [r["est_rb"] for r in rows]
    e_q = [r["est_rb_sem"] for r in rows]
    ax2.errorbar(x_q, y_q, yerr=e_q, fmt="o", color="#1d4e78", ms=6, capsize=2.5,
                 label="QMC, L=8 (M=16…96 combined)")
    ax2.plot(x_ex, y_ex, "D", color="#bc7800", ms=6, label="exact finite-Trotter transfer (M=8,10,12)")
    xx = np.linspace(0, 16.2, 50)
    ax2.plot(xx, fit["a_inf"] + fit["c"] * xx * 1e-3, "-", color="#1d4e78", lw=1.4,
             label=rf"$1/M^2$ fit: $a_\infty={fit['a_inf']:.5f}\pm{fit['a_inf_sem']:.5f}$")
    ax2.axhspan(0.301949481 - 2e-6, 0.301949481 + 2e-6, color="0.4", alpha=.25, lw=0)
    ax2.axhline(0.301949481, color="0.25", ls="--", lw=1.0, label="ED L=8 (exact quantum)")
    ax2.axhline(0.301968579, color="#1d4e78", ls=":", lw=1.1, label="transfer matrix (infinite chain)")
    ax2.set(xlabel=r"$10^{3}/M^{2}$", ylabel=r"$\langle\sum_i\sigma_i^x\rangle_{\rm rot}$",
            xlim=(-0.3, 16.5))
    ax2.set_title(r"(b) QMC Trotter extrapolation ($\Delta=.2$, $T=.2570$, $h^\ast$)",
                  fontsize=10.5, loc="left")
    ax2.legend(frameon=False, fontsize=7.0, loc="upper left")
    for mm, r in zip([15.6, 11.0, 7.8], ex["rows"]):
        ax2.annotate(f"M={r['M']}", (1e3 / r["M"] ** 2, r["est"]),
                     textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7.5,
                     color="#8a5a00")

    tf = df["transfer"]["per_site"]
    items = [
        ("transfer matrix\n(reference)", tf, 0.0, "#444444"),
        ("QMC n=8\n(M extrap.)", df["df_n8_extrapolated"]["per_site"],
         df["df_n8_extrapolated"]["sem_per_site"], "#1d4e78"),
        ("QMC n=4\n(M extrap.)", df["df_n4_extrapolated"]["per_site"],
         df["df_n4_extrapolated"]["sem_per_site"], "#4b86b4"),
        ("QMC n=8\n(M=32 raw)", df["df_n8_M32_raw"]["per_site"],
         df["df_n8_M32_raw"]["sem_per_site"], "#8fb8d8"),
        ("MPS\n(L<=32, 1/L)", -3.34e-4, 0.06e-4, "#bc7800"),
    ]
    xs = np.arange(len(items))
    ax3.axhline(tf * 1e4, color="#444444", ls="--", lw=1.0)
    for i, (lab, val, sem, col) in enumerate(items):
        ax3.errorbar([i], [val * 1e4], yerr=[sem * 1e4], fmt="o", color=col, ms=6.5,
                     capsize=3)
    ax3.set_xticks(xs)
    ax3.set_xticklabels([it[0] for it in items], fontsize=7.4)
    ax3.set_ylabel(r"$\Delta f$ per site $\ / \ 10^{-4}$")
    ax3.set_ylim(-3.47, -3.26)
    ax3.set_title(r"(c) independent $\Delta f(h^\ast)$ ($\Delta=.2$, $T=.2570$)",
                  fontsize=10.5, loc="left")
    save(fig, "ft-tc-convergence-independent", plt)
    return dict(inputs=[str(RUNS / "2026-12-15-ft-tc-upperbranch-n18" / "README.md"),
                        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "analysis.json"),
                        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "exact_trotter_L8.json"),
                        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "df_analysis.json"),
                        str(RUNS / "2026-12-19-ft-tc-mps-pilot" / "README.md")])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plt = setup_matplotlib()
    manifest = dict(script_sha256=sha256(__file__), figures={})
    for name, fn in [("ft-tc-free-energy-displacement", fig_free_energy),
                     ("ft-tc-phase-diagram-delta02", fig_phase_diagram),
                     ("ft-tc-tricritical-line", fig_tricritical_line),
                     ("ft-tc-convergence-independent", fig_convergence)]:
        info = fn(plt)
        files = [f"{name}.{ext}" for ext in ("pdf", "png")]
        manifest["figures"][name] = dict(
            files=files, inputs=info["inputs"],
            outputs_sha256={f: sha256(OUT / f) for f in files})
        print("wrote", name)
    (OUT / "figures-manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
