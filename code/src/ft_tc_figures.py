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
        ("2026-12-19-ft-tc-transfer-extra", "T0.247500.json"),
        ("2026-12-18-ft-tc-transfer-slice", "T0.250000.json"),
        ("2026-12-19-ft-tc-transfer-extra", "T0.252500.json"),
        ("2026-12-18-ft-tc-transfer-near", "T0.255000.json"),
        ("2026-12-19-ft-tc-transfer-extra", "T0.256000.json"),
        ("2026-12-18-ft-tc-transfer-close", "T0.256500.json"),
        ("2026-12-19-ft-tc-transfer-bracket-020tight", "T0.257020.json"),
    ]
    T, g, phi = [], [], []
    for d, f in cases:
        x = read_json(RUNS / d / "run" / f)
        p0 = next(p for p in x["probes"] if p["offset"] == 0)
        T.append(x["T"])
        g.append(x["center"])
        phi.append(p0["tracks"]["fine"]["phi"])
    return np.array(T), np.array(g), np.array(phi)


def load_ed_anchors():
    """N=12 finite-ring equal-energy anchors (main-slice + intermediate runs)."""
    rows = list(csv.DictReader(
        (RUNS / "2026-12-17-ft-tc-main-slice" / "boundary-anchors.csv").open(encoding="utf-8")))
    out = []
    for r in rows:
        if int(r["N"]) == 12 and float(r["T"]) < 0.257:
            g = float(r["g_equal_grid_minimum"])
            h = float(r["h_at_minimum"])
            out.append((float(r["T"]), g, h / (4 * g)))
    # results/runs/2026-12-17-ft-tc-main-slice-intermediate/README.md 结果表
    out += [(0.2475, 0.489283795725485, 0.11068329),
            (0.2525, 0.489031543698740, 0.07793678)]
    out.sort()
    return np.array(out)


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
    ax1.set_ylim(-3.2, 3.35)
    ax1.set_xlim(0, 0.32)

    tg = np.linspace(0.245, T_STAR, 50)
    pred = [phi_prediction(t) for t in tg]
    ax2.plot(tg, pred, "-", color="#16314b", lw=1.8,
             label=r"sixth-order prediction $\varphi_\ast(T)$")
    ax2.plot(T, phi, "o", color="#c04820", mec="white", ms=7.5, label="transfer coexistence jump")
    ed = load_ed_anchors()
    ax2.plot(ed[:, 0], ed[:, 2], "o", mfc="none", mec="#1d4e78", ms=8.5, mew=1.4,
             label=r"$N=12$ ED equal-energy anchors")
    ax2.axvline(T_STAR, color="0.45", ls="--", lw=1.0)
    ax2.text(T_STAR - 0.00012, 0.075, r"$T^\ast$", ha="right", va="bottom", fontsize=10)
    ax2.set(xlabel=r"$T$", ylabel=r"equilibrium displacement $\varphi_{\rm eq}$",
            ylim=(0, 0.135), xlim=(0.2445, 0.2585))
    ax2.set_title(r"$\Delta=0.2$: coexistence displacement jump", fontsize=11, loc="left")
    ax2.legend(frameon=False, fontsize=8.5, loc="upper right")
    save(fig, "ft-tc-free-energy-displacement", plt)
    return dict(inputs=[str(RUNS / "2026-12-18-ft-tc-transfer-slice" / "run" / "T0.250000.json"),
                        str(RUNS / "2026-12-19-ft-tc-transfer-extra" / "run"),
                        str(RUNS / "2026-12-19-ft-tc-transfer-bracket-020tight" / "run" / "T0.257020.json"),
                        str(RUNS / "2026-12-17-ft-tc-main-slice" / "boundary-anchors.csv"),
                        str(RUNS / "2026-12-17-ft-tc-main-slice-intermediate" / "README.md")])


def fig_phase_diagram(plt):
    Ts = np.linspace(0.244, 0.267, 80)
    gl = np.array([normal_curvature(float(t), J, DELTA, OMEGA, 0)["g_local"] for t in Ts])
    Tf, gf, _ = load_main_slice()
    ed_anchors = load_ed_anchors()
    cont = []
    for d, f in [("2026-12-19-ft-tc-transfer-bracket-020tight", "T0.257280.json"),
                 ("2026-12-18-ft-tc-transfer-bracket", "T0.257500.json"),
                 ("2026-12-18-ft-tc-transfer-close", "T0.258000.json"),
                 ("2026-12-18-ft-tc-transfer-near", "T0.260000.json"),
                 ("2026-12-18-ft-tc-transfer-slice", "T0.265000.json")]:
        c = read_json(RUNS / d / "run" / f)
        cont.append((c["T"], c["g_local"]))
    cont = np.array(cont)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    ax.plot(Ts, gl, "-", color="#16314b", lw=1.8, label=r"infinite-chain local threshold $g_{\rm local}(T)$")
    ax.fill_between(Ts, gl, 0.4897, color="#f3d9cf", alpha=.55, lw=0)
    ax.fill_between(Ts, 0.4883, gl, color="#e3eef6", alpha=.6, lw=0)
    ax.plot(Tf, gf, "o", color="#c04820", mec="white", ms=7.5,
            label=r"finite-displacement crossing $g_{\rm equal}$ (transfer)")
    ax.plot(ed_anchors[:, 0], ed_anchors[:, 1],
            "x", color="#7a2e16", ms=7, mew=1.5, label=r"$N=12$ equal-energy anchors (ED)")
    ax.plot(cont[:, 0], cont[:, 1], "s", mfc="none", mec="#246bad", ms=8, mew=1.4,
            label=r"continuous-onset anchors (transfer)")
    ax.plot([T_STAR], [G_STAR], "*", color="#8a3d9a", ms=16, mec="white", mew=.8,
            label=r"thermal-tricritical candidate $(T^\ast,g^\ast)$")
    ax.text(0.2475, 0.48905, "normal locally stable\n" + r"$\varphi=0,\ g<g_{\rm local}$", fontsize=9.0, color="#23445c")
    ax.text(0.2475, 0.48955, "ordered branch\n" + r"$\varphi_{\rm eq}\neq0,\ g>g_{\rm local}$", fontsize=9.0, color="#7a2e16")
    ax.text(0.2612, 0.48840, "continuous\nonset", fontsize=9.5, color="#1d4e78")
    ax.set(xlabel=r"$T$", ylabel=r"coupling $g$", xlim=(0.2445, 0.267),
           ylim=(0.4883, 0.4897))
    ax.set_title(r"$\Delta=0.2$, $J=-0.2$, $\omega=1$: main-slice boundary anchors",
                 fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")
    ax.text(0.004, 0.02, "Anchors only. For $T<T^\\ast$, ordered is global for $g>g_{\\rm equal}$ (markers); $g_{\\rm local}$ is the normal-state spinodal. No interpolated boundary is claimed.",
            transform=ax.transAxes, fontsize=8, color="0.3")
    save(fig, "ft-tc-phase-diagram-delta02", plt)
    return dict(inputs=[str(RUNS / "2026-12-17-ft-tc-main-slice" / "boundary-anchors.csv"),
                        str(RUNS / "2026-12-17-ft-tc-main-slice-intermediate" / "README.md"),
                        str(RUNS / "2026-12-19-ft-tc-transfer-extra" / "run"),
                        str(RUNS / "2026-12-19-ft-tc-transfer-bracket-020tight" / "run" / "T0.257020.json"),
                        str(RUNS / "2026-12-19-ft-tc-transfer-bracket-020tight" / "run" / "T0.257280.json")])


def fig_tricritical_line(plt):
    rows = list(csv.DictReader(
        (RUNS / "2026-12-18-ft-tc-bracket-summary" / "summary.csv").open(encoding="utf-8")))

    def t_upper(delta):
        lo, hi = 0.05, 0.35
        flo = infinite_coefficients(lo, J, delta)["a4"]
        fhi = infinite_coefficients(hi, J, delta)["a4"]
        if flo * fhi > 0:
            return None
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            fm = infinite_coefficients(mid, J, delta)["a4"]
            if (fm > 0) == (fhi > 0):
                hi, fhi = mid, fm
            else:
                lo, flo = mid, fm
        return 0.5 * (lo + hi)

    grid = [0.0 + i * 0.395 / 22 for i in range(23)]
    curve = [t_upper(d) for d in grid]
    fig, (ax, iax) = plt.subplots(1, 2, figsize=(10.2, 4.4),
                                  gridspec_kw=dict(width_ratios=[2.5, 1]), layout="constrained")
    ax.plot(grid, curve, "-", color="#16314b", lw=1.8,
            label=r"zero-field $a_4(T,\Delta)=0$ (upper branch)")
    for r in rows:
        d = float(r["Delta"]); tl = float(r["T_low_first_order"])
        th = float(r["T_high_continuous"]); tu = float(r["T_upper_zero_field"])
        ax.plot([d, d], [tl, th], color="#b8452b", lw=4.2, solid_capstyle="butt")
        ax.plot(d, tu, "o", color="#bc7800", ms=6.5, mec="white", mew=1.1)
    ex0 = read_json(RUNS / "2026-12-19-ft-tc-delta0-exact" / "exact_delta0.json")
    ax.plot([0.0], [ex0["T_upper_a4_root"]], "D", mfc="white", mec="#bc7800", ms=7.5,
            mew=1.5, label=r"$\Delta=0$: exact 1D TFIM")
    ax.plot([], [], color="#b8452b", lw=4.2, label="bracket [first-order, continuous]")
    ax.plot([], [], "o", color="#bc7800", ms=6.5, label=r"$T_{\rm upper}$ from $a_4$")
    ax.set(xlabel=r"$\Delta$", ylabel=r"$T$", xlim=(-0.005, 0.405), ylim=(0.165, 0.265))
    ax.set_title(r"FT-TC tricritical line: seven $\Delta$ brackets ($J=-0.2,\ \omega=1$)",
                 fontsize=10.5)
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")
    dl = [float(r["Delta"]) for r in rows]
    wd = [(float(r["bracket_width"])) * 1e4 for r in rows]
    iax.bar(dl, wd, width=0.012, color="#b8452b", alpha=.85)
    iax.set_xlabel(r"$\Delta$", fontsize=9)
    iax.set_ylabel(r"bracket width $/10^{-4}$", fontsize=9)
    iax.tick_params(labelsize=8)
    iax.set_title("bracket widths", fontsize=9.5)
    iax.grid(alpha=.25)
    save(fig, "ft-tc-tricritical-line", plt)
    return dict(inputs=[str(RUNS / "2026-12-18-ft-tc-bracket-summary" / "summary.csv"),
                        str(RUNS / "2026-12-19-ft-tc-delta0-exact" / "exact_delta0.json")])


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
    ana2 = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "analysis.json")
    ex2 = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "exact_trotter_L8.json")
    df2 = read_json(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "df_analysis.json")
    ana3 = read_json(RUNS / "2026-12-19-ft-tc-qmc-D03" / "analysis.json")
    df3 = read_json(RUNS / "2026-12-19-ft-tc-qmc-D03" / "df_analysis.json")
    c1, c2 = "#1d4e78", "#c04820"
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.6, 4.5), layout="constrained")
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

    # (b) QMC Trotter extrapolation via the bias against the ED reference
    for ana, col, mk, dlab in ((ana2, c1, "o", r"$\Delta=.2$"),
                               (ana3, c2, "s", r"$\Delta=.3$")):
        ed = ana["ed_L8"]
        fit = ana["trotter_fit"]
        xq = [1e3 / r["M"] ** 2 for r in ana["rows"]]
        yq = [(r["est_rb"] - ed) * 1e4 for r in ana["rows"]]
        eq = [r["est_rb_sem"] * 1e4 for r in ana["rows"]]
        ax2.errorbar(xq, yq, yerr=eq, fmt=mk, color=col, ms=5.8, capsize=2.5,
                     label=dlab + " QMC, $L=8$")
        xx = np.linspace(0, 8.1, 50)
        ax2.plot(xx, (fit["a_inf"] - ed) * 1e4 + fit["c"] * xx * 1e-3 * 1e4,
                 "-", color=col, lw=1.4, label=dlab + r" $1/M^2$ fit")
    x_ex = [1e3 / r["M"] ** 2 for r in ex2["rows"]]
    y_ex = [(r["est"] - ana2["ed_L8"]) * 1e4 for r in ex2["rows"]]
    ax2.plot(x_ex, y_ex, "D", color="#bc7800", ms=5.5,
             label=r"$\Delta=.2$ exact Trotter (M=8,10,12)")
    ax2.axhline(0, color="0.3", ls="--", lw=1.0)
    ax2.set(xlabel=r"$10^{3}/M^{2}$", ylabel=r"$\langle\sum_i\sigma_i^x\rangle_{\rm rot}-{\rm ED}_{L=8}$ / $10^{-4}$",
            xlim=(-0.3, 8.3), ylim=(-2.5, 24.5))
    ax2.set_title(r"(b) QMC Trotter extrapolation, two $\Delta$", fontsize=10.5, loc="left")
    ax2.legend(frameon=False, fontsize=7.0, loc="lower right")
    ax2.text(0.03, 0.97,
             f"$\\Delta=.2$: $a_\\infty=0.301958\\pm0.000030$\n"
             f"$\\Delta=.3$: $a_\\infty=0.290304\\pm0.000045$",
             transform=ax2.transAxes, va="top", ha="left", fontsize=7.4)

    # (c) deviation of the independent Delta-f from the transfer value
    def devs(dfd):
        tf = dfd["transfer"]["per_site"]
        return {k: ((dfd[f"df_{v}"]["per_site"] - tf) * 1e4,
                    dfd[f"df_{v}"]["sem_per_site"] * 1e4)
                for k, v in (("n8", "n8_extrapolated"), ("n4", "n4_extrapolated"),
                             ("raw", "n8_M32_raw"))}
    d2, d3 = devs(df2), devs(df3)
    for i, k in enumerate(("n8", "n4", "raw")):
        ax3.errorbar(i - 0.13, d2[k][0], yerr=d2[k][1], fmt="o", color=c1, ms=6.5, capsize=3)
        ax3.errorbar(i + 0.13, d3[k][0], yerr=d3[k][1], fmt="s", color=c2, ms=6.5, capsize=3)
    ax3.errorbar([3.0], [0.06426], yerr=[0.06], fmt="D", color="#bc7800", ms=6.5, capsize=3)
    ax3.axhline(0, color="0.35", ls="--", lw=1.0)
    ax3.set_xticks([0, 1, 2, 3])
    ax3.set_xticklabels(["QMC n=8\nextrap.", "QMC n=4\nextrap.", "QMC M=32\nraw",
                         "MPS\n($L\\leq32$)"], fontsize=7.4)
    ax3.set_ylabel(r"$(\Delta f-\Delta f_{\rm transfer}) / 10^{-4}$")
    ax3.set_ylim(-0.035, 0.145)
    ax3.set_title(r"(c) independent $\Delta f$ vs transfer", fontsize=10.5, loc="left")
    ax3.plot([], [], "o", color=c1, ms=6, label=r"$\Delta=.2$")
    ax3.plot([], [], "s", color=c2, ms=6, label=r"$\Delta=.3$")
    ax3.legend(frameon=False, fontsize=7.5, loc="upper left")
    save(fig, "ft-tc-convergence-independent", plt)
    return dict(inputs=[
        str(RUNS / "2026-12-15-ft-tc-upperbranch-n18" / "README.md"),
        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "analysis.json"),
        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "exact_trotter_L8.json"),
        str(RUNS / "2026-12-19-ft-tc-qmc-cluster" / "df_analysis.json"),
        str(RUNS / "2026-12-19-ft-tc-qmc-D03" / "analysis.json"),
        str(RUNS / "2026-12-19-ft-tc-qmc-D03" / "df_analysis.json"),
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
