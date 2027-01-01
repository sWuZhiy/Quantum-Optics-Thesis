"""Audit the low-T rectangle and plot onset order at increasing g.

Checksums, interval tests and the two report replays precede the numerical
rendering. The stored 512 nodes are inputs, not recomputed by this script.
"""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval, chebval2d

import ft_tc_global_join as join
import ft_tc_rectangle as rectangle
from ft_tc_enclosure import S, scaled
from ft_tc_global_join import HERE, OLD, ROOT, box, digest, need


def check_sources(record, paths):
    expected = {p.relative_to(ROOT).as_posix() for p in paths}
    need(set(record["hashes"]) == expected, "unexpected sources")
    for rel, hashed in record["hashes"].items():
        data = (ROOT / rel).read_bytes()
        if rel.endswith(".py"):
            lf = data.replace(b"\r\n", b"\n")
            need(hashed in {join.sha(lf), join.sha(lf.replace(b"\n", b"\r\n"))},
                 "code digest " + rel)
        else:
            need(hashed == join.sha(data), "input digest " + rel)


def cover(rows, key, start, end):
    edge = scaled(start)
    for row in rows:
        cell = box(row[key])
        need(edge == cell.lo < cell.hi, "gap or overlap on " + key)
        edge = cell.hi
    need(edge == scaled(end), "missing endpoint on " + key)


def check_rectangle(report, fold):
    need((report["seed"], report["model"], report["grid"], report["T"],
          report["delta"], report["max_error"]) ==
         (None, {"J": "-0.2", "omega": "1"}, [64, 8], ["0.1", "0.14"],
          ["0.4001", "0.40026"], "0.00000001"), "wrong model, rectangle or budget")
    topo = report["topology"]
    cover(topo["tiles"], "s", "-1", "1")
    need(len(topo["ends"]) == 2 and all(box(p).lo > 0 for p in topo["ends"]),
         "endpoint sign")
    regimes = {"falling": ("-1", "-.6", -1), "convex": ("-.6", "-.2", 1),
               "rising": ("-.2", "1", 1)}
    for row in topo["tiles"]:
        left, right, sign = regimes[row["kind"]]
        s = box(row["s"])
        need(scaled(left) <= s.lo < s.hi <= scaled(right) and
             box(row["F_delta"]).lo > 0 and box(row["partial"]).sign() == sign,
             "quartic derivative sign")
    s = (7 / box(fold["T"]) - 60) / 10
    d = box(fold["delta"])
    need(s.pair() == report["fold_s"] and d.pair() == report["fold_delta"] and
         scaled("-.6") < s.lo < s.hi < scaled("-.2") and
         scaled(".40025851") < d.lo < d.hi < scaled(".400258515"), "fold location")

    # At h^2 = 1.6 the quadratic cost already beats the linear tail.
    counts = Counter()
    cover(report["coverage"], "s", "-1", "1")
    for strip in report["coverage"]:
        a = scaled(strip["a_lower"])
        need(a > S // 5 and 16 * a * a * scaled("1.6") > S**3, "field tail")
        cover(strip["fields"], "x", "0", "1.6")
        for tile in strip["fields"]:
            x = box(tile["x"])
            if set(tile) == {"x", "ring"}:
                need(x.lo > 0 and scaled(tile["ring"]) > 0, "periodic bound")
                counts["ring"] += 1
            else:
                need(set(tile) == {"x", "schur"} and x.hi <= scaled(".3") and
                     set(tile["schur"]) == {"W", "shift", "trace", "det"} and
                     min(map(scaled, tile["schur"].values())) > 0, "Schur bound")
                counts["schur"] += 1
    print(len(topo["tiles"]), "derivative strips,", len(report["coverage"]),
          "field strips,", dict(counts), flush=True)


def audit():
    report = json.loads((HERE / "rectangle.json").read_bytes())
    summary = json.loads((HERE / "summary.json").read_bytes())
    raw, meta = (HERE / "grid" / k for k in ("nodes.jsonl.gz", "nodes.json"))
    check_sources(report, [raw, meta, Path(rectangle.__file__), OLD / "certificate.json"])
    paths = [Path(join.__file__), OLD / "certificate.json", OLD / "pair-jump.json",
             HERE / "pocket.json"]
    paths.extend(HERE / sub / name for sub in ("", "repeat")
                 for name in ("touch.json", "continuous.json"))
    check_sources(summary, paths)
    grid = join.load(meta, "source", 5)
    need((grid["NB"], grid["ND"], grid["degree"], grid["sha256"]) ==
         (64, 8, 40, digest(raw)), "wrong node set")
    fold = summary["folds"]["touch"]
    check_rectangle(report, fold)
    # Verify the actual magnitudes as well as signs and coverage. Reuse the
    # outward arithmetic to avoid turning any sign decision into a float test.
    rectangle.budgets()
    with gzip.open(raw, "rt", encoding="ascii") as stream:
        coeffs = rectangle.matrices([json.loads(line) for line in stream])
    need(report["topology"] == rectangle.topo(coeffs) and
         report["coverage"] == rectangle.domain(coeffs), "rectangle replay")
    replay = join.evaluate()
    # A new checkout has a new HEAD and may use different source line endings.
    need(dict(replay, base=summary["base"], hashes=summary["hashes"]) == summary,
         "global summary replay")
    cuts = [w for w in summary["widths"] if w["axis"] == "T"]
    need([w["delta"] for w in cuts] == ["0.4001", "0.4002", "0.40024", "0.40025851"],
         "wrong sections")
    for left, right in zip(cuts, cuts[1:]):
        need(box(left["left"]).hi < box(right["left"]).lo and
             box(right["right"]).hi < box(left["right"]).lo, "interval nesting")
    need(box(cuts[-1]["left"]).hi < box(fold["T"]).lo and
         box(fold["T"]).hi < box(cuts[-1]["right"]).lo, "tip temperature")
    return coeffs["a4"], cuts, fold


def mid(pair):
    return sum(map(float, pair)) / 2


def numerical_curve(data, cuts, fold):
    """Float bisection of the 2D Chebyshev interpolant, for display only."""
    c = np.array([[(v.lo + v.hi) / (2*S) for (v,) in row] for row in data])

    def contour(temperatures):
        s = (7 / np.asarray(temperatures) - 60) / 10
        rows = chebval(s, c.T)
        # F increases strictly along Delta. Values outside its displayed
        # range saturate at the corresponding edge of the rectangle.
        lo, hi = -np.ones_like(s), np.ones_like(s)
        for _ in range(50):
            m = (lo + hi) / 2
            negative = chebval(m, rows, tensor=False) < 0
            lo, hi = np.where(negative, m, lo), np.where(negative, hi, m)
        return .40018 + .00008 * (lo + hi) / 2

    anchors = [(mid(cut[k]), float(cut["delta"])) for cut in cuts for k in ("left", "right")]
    anchors.append((mid(fold["T"]), mid(fold["delta"])))
    t, d = np.array(anchors).T
    error = np.max(np.abs(contour(t) - d))
    residual = np.max(np.abs(chebval2d((d - .40018) / .00008, (7 / t - 60) / 10, c)))
    need(error < 1e-13 and residual < 1e-15, "illustration misses certified markers")
    print(f"Plot check at 8 roots and fold: max |Delta difference| {error:.4g}, "
          f"max |quartic residual| {residual:.4g} (floating point)")
    return contour


def plot(data, cuts, fold, output):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FormatStrFormatter

    available = {f.name for f in font_manager.fontManager.ttflist}
    fonts = ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei")
    font = next((name for name in fonts if name in available), None)
    need(font, "install a Chinese font: " + ", ".join(fonts))
    ink, muted, warm, cool, tip = "#152F43", "#466073", "#B54616", "#126E75", "#592C8A"
    mpl.rcParams.update({"font.family": [font, "DejaVu Sans"], "mathtext.fontset": "dejavusans",
                         "font.size": 12, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": "#A8BCC1"})
    curve = numerical_curve(data, cuts, fold)
    dt, tt = mid(fold["delta"]), mid(fold["T"])
    base = float(cuts[-1]["delta"])
    fig = plt.figure(figsize=(14, 8), facecolor="white")
    main = fig.add_axes([.086, .204, .493, .515])
    zoom = fig.add_axes([.684, .204, .278, .515])
    fig.text(.062, .913, "纵场增大时，低温一级相变窗口收窄至零", fontsize=22, weight="bold")
    fig.text(.063, .855, r"每个点固定纵场 $\Delta$ 和温度 $T$，从小到大扫描耦合 $g$，"
             r"判断超辐射首次出现时的相变阶数。", color=muted, fontsize=13)
    fig.text(.963, .917, r"$J=-0.2\quad \omega=1$", ha="right", color=muted, fontsize=14)
    main.set_title("A   低温矩形", loc="left", weight="bold", pad=13)
    zoom.set_title("B   切触点附近放大", loc="left", weight="bold", pad=13)

    def panel(ax, limits, selected, xlim, transform):
        tlo, thi = limits
        times = np.unique([*np.linspace(tlo, thi, 601), tt,
                           *(mid(w[k]) for w in selected for k in ("left", "right"))])
        x = transform(curve(times))
        left = max(xlim[0], transform(.4001))
        right = min(xlim[1], transform(.40026))
        ax.set_xlim(*xlim)
        ax.set_ylim(*limits)
        ax.axvspan(left, right, color="#DDF1F2", lw=0)
        ax.fill_betweenx(times, left, np.maximum(x, left), color="#FCE7CD", lw=0)
        ax.grid(axis="y", color="white", lw=1.2)
        line = (times >= mid(cuts[0]["left"])) & (times <= mid(cuts[0]["right"]))
        ax.plot(x[line], times[line], color=ink, lw=1.8, ls=(0, (4, 3)))
        for w in selected:
            d = transform(float(w["delta"]))
            t = [mid(w[k]) for k in ("left", "right")]
            ax.plot([d, d], t, lw=4.6, color=warm, marker="o", markersize=8.5,
                    markerfacecolor="white", markeredgewidth=2.3, zorder=4)
        ax.plot(transform(dt), tt, marker="*", ms=19, mec="white", mfc=tip,
                mew=1, clip_on=False, zorder=5)
        ax.tick_params(length=0, pad=8, labelsize=11)
        for spine in ax.spines.values():
            spine.set_visible(False)

    panel(main, (.1, .14), cuts[:3], (.400096, .40026), lambda d: d)
    main.set_yticks(np.linspace(.1, .14, 5))
    main.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    main.set_xticks([.4001, .40015, .40020, .40024, .40026])
    main.xaxis.set_major_formatter(FormatStrFormatter("%.5f"))
    main.set_xlabel(r"纵场 $\Delta$", labelpad=10)
    main.set_ylabel(r"温度 $T$", labelpad=9)
    main.text(.400149, .1225, "一级相变", color=warm, fontsize=16, weight="bold", ha="center")
    main.text(.400206, .1055, "连续相变", color=cool, fontsize=16, weight="bold", ha="center")
    main.annotate("见图 B", (dt, tt), xytext=(.400238, .1357), fontsize=11.5, color=tip,
                  arrowprops=dict(arrowstyle="->", shrinkB=10, color=tip, lw=1.2,
                                  connectionstyle="arc3,rad=-0.22"))
    panel(zoom, (.12547, .12573), cuts[3:], (-3, 7), lambda d: (d - base) * 1e9)
    zoom.set_yticks([.12548, .12554, .12560, .12566, .12572])
    zoom.yaxis.set_major_formatter(FormatStrFormatter("%.5f"))
    zoom.set_xticks([-2, 0, 2, 4, 6])
    zoom.set_xlabel(r"纵场偏移 $10^9\,(\Delta-0.40025851)$", labelpad=10)
    zoom.text(.31, .91, r"$\Delta=0.40025851$", fontsize=12, ha="center",
              transform=zoom.transAxes, color=warm)
    zoom.text(.5, .058, f"一级温区宽度约 {mid(cuts[-1]['width']):.6f}",
              transform=zoom.transAxes, ha="center", color=ink, fontsize=11.5)
    zoom.annotate("切触点", ((dt-base)*1e9, tt), xytext=(4.1, .125665),
                  arrowprops=dict(arrowstyle="->", shrinkB=10, color=tip, lw=1.2),
                  fontsize=12, color=tip)
    handles = [
        Line2D([], [], color=warm, lw=4, marker="o", markerfacecolor="white", markeredgewidth=2,
               label="夹定的一级温区及两端三临界点"),
        Line2D([], [], color=tip, marker="*", ls="", ms=15,
               label=fr"切触点 $(\Delta,T)\approx({dt:.11f},\,{tt:.9f})$"),
        Line2D([], [], color=ink, lw=1.8, ls=(0, (4, 3)),
               label=r"逐温求解 $a_4=0$ 的数值示意"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=11.3,
               bbox_to_anchor=(.51, .015), columnspacing=2)
    metadata = {key: digest(path) for key, path in
                (("Script", Path(__file__)), ("Rectangle", HERE / "rectangle.json"),
                 ("Summary", HERE / "summary.json"))}
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("xb") as stream:
        fig.savefig(stream, format="png", dpi=145, metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    target = parser.parse_args().output
    if target.exists():
        raise FileExistsError(target)
    plot(*audit(), target)
