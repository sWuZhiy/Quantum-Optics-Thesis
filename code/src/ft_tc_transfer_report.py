"""Audit the recorded FT-TC transfer slice. No new diagonalization or search."""
import argparse
import csv
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path

from ft_tc_main_slice import sha256, write_json
from ft_tc_main_slice_report import verify_provenance
from ft_tc_transfer_slice import weights, g_equal, accelerate, retain_grid_minimum


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require(flag, label):
    if not flag:
        raise ValueError(label)


def replay_minima(data, floor):
    """Reconcile archived scans in memory only. Reject changes to the onset
    or a resolved branch. No correction to the underlying samples is made.
    """
    changes = []
    for name, scan in data["scans"].items():
        for rec in [scan["equal"], *scan["fixed_g"]]:
            require(rec["best"] in rec["candidates"] and
                    rec["best"]["value"] == min(p["value"] for p in rec["candidates"]),
                    "reported candidate mismatch")
            change = retain_grid_minimum(rec)
            if change:
                if "offset" in rec:
                    require(change["before"]["value"]-change["after"]["value"] <= floor,
                            "grid changes a resolved D; repeat optimization")
                changes.append(dict(change, T=data["T"], scan=name, offset=rec.get("offset")))
        require(min(data["g_local"],scan["equal"]["best"]["value"]) == scan["onset"],
                "grid changes onset; repeat the fixed-g search")
    return changes


def audit_case(cfg, case, data, corrections=None):
    changes = replay_minima(data, cfg["diagnostic_floor_D"])
    if corrections is not None:
        corrections.extend(changes)
    raw = {(h,m): f for h,m,f,_,_ in data["transfer"]["rows"]}
    fit = {name: weights(**window) for name,window in cfg["windows"].items()}
    omega = cfg["omega"]
    def df(h, name):
        return math.fsum(w*(raw[h,m]-raw[0,m]) for m,w in fit[name].items())

    require(data["T"] == case["T"], "temperature")
    for spec in cfg["scans"]:
        scan = data["scans"][spec["name"]]
        e = scan["equal"]
        require(e["grid"][0] == case.get("equality_floor",cfg["h_floor"]) and
                math.isclose(e["grid"][-1],8*data["g_local"]**2/omega), "onset bounds")
        require(len(scan["fixed_g"]) == len(case["offsets"]), "offset count")
        for i, rec in enumerate([e] + scan["fixed_g"]):
            if i:
                require(rec["offset"] == case["offsets"][i-1] and
                        rec["g"] == data["center"] + rec["offset"], "coupling")
                require(rec["grid"][0] == 0 and
                        math.isclose(rec["grid"][-1],4*rec["g"]**2/omega), "D bounds")
            require(len(rec["grid"]) == len(rec["values"]), "grid count")
            pts = list(zip(rec["grid"], rec["values"]))
            pts += [(p["h"],p["value"]) for p in rec["candidates"]]
            for h,v in pts:
                x = df(h, spec["window"])
                y = (x + omega*h*h/(16*rec["g"]**2)) if i else g_equal(h,x,omega)
                require(math.isclose(v,y,rel_tol=1e-11,abs_tol=1e-14), "raw objective mismatch")
            require(rec["best"] in rec["candidates"] and
                    rec["best"]["value"] == min(v for _,v in pts),
                    "unreported lower sampled value")
    normal = accelerate(data["normal_nlce"]["F"])
    probes = data["probes"] + data["extra"]
    if data["onset_check"]:
        probes.append(data["onset_check"])
    for probe in probes:
        if "unresolved" in probe:
            continue
        nlce = accelerate(probe["nlce"]["F"])
        for name in ("previous","last"):
            require(nlce[name]-normal[name] == probe["df"][name], "NLCE subtraction")
        for name in fit:
            require(math.isclose(df(probe["h"], name),probe["df"][name],
                                 rel_tol=1e-11,abs_tol=1e-14), "probe mismatch")
    fields = sorted(set(h for h,m in raw if all((h,k) in raw for k in fit["main"])))
    return [(h,df(h,"main")) for h in fields]


def plot(out, cfg, cases, curves):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D

    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((s for s in ["Microsoft YaHei","Noto Sans CJK SC","SimHei"] if s in fonts),None)
    if font:
        plt.rcParams["font.family"] = [font, "DejaVu Sans"]
    plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False,
                         "axes.edgecolor":"#bcc7cf","xtick.color":"#3a4b60",
                         "ytick.color":"#3a4b60","font.size":11})
    nc = len(cases)
    fig, axs = plt.subplots(1, nc, figsize=(5.5*nc, 4.7), squeeze=False)
    axs = axs[0]
    fig.subplots_adjust(left=.074, right=.978, top=.74, bottom=.19, wspace=.24)
    colors = ["#246bad","#64748b","#c04820"]
    styles = ["-", "--","-"]
    titles = []
    for spec in cfg["cases"]:
        if "sextic_fields" in spec:
            titles.append("三临界候选" if font else "Tricritical candidate")
        elif spec.get("center") == "onset":
            titles.append("一级交叉" if font else "First-order crossing")
        else:
            titles.append("连续起始" if font else "Continuous onset")
    settings = cfg.get("plot", {})
    limits = settings.get("limits", [[7,.215,-2.6,5.],[9,.044,-3.6,10.]])
    step = settings.get("offset", 5e-6)
    steps_ax = []
    for data in cases:
        offs = [r["offset"] for r in data["scans"]["fine"]["fixed_g"]]
        if -step in offs and step in offs:
            steps_ax.append(step)
        else:
            pairs = [abs(o) for o in offs if o > 0 and -o in offs]
            steps_ax.append(max(pairs) if pairs else 0.0)
    step_show = step if all(s == step for s in steps_ax) else None
    for ax, data, curve, title, (power,xmax,ymin,ymax), step_ax in zip(
            axs,cases,curves,titles,limits,steps_ax,strict=True):
        label_t = f"{data['T']:.7f}" if data["T"] != round(data["T"],3) else f"{data['T']:.3f}"
        ax.set_title(f"T = {label_t}     {title}",loc="left",fontsize=14,color="#102d48",pad=11)
        ax.grid(axis="y",color="#edf1f4")
        ax.axhline(0,color="#9aa7b3",lw=1)
        ax.set(xlim=(0,xmax),ylim=(ymin,ymax))
        ax.locator_params(axis="x", nbins=6)
        ax.set_xlabel(r"$h=4g\varphi$")
        ax.set_ylabel(r"$D_g(h)\ /\ 10^{-"+str(power)+r"}$")
        for off,color,style in zip([-step_ax,0,step_ax],colors,styles):
            track = next((r for r in data["scans"]["fine"]["fixed_g"] if r["offset"]==off), None)
            if track is None:
                continue
            g = track["g"]
            points = [(h,(cfg["omega"]*h*h/(16*g*g)+v)*10**power)
                      for h,v in curve if h<xmax*1.25]
            ax.plot(*zip(*points), color=color,ls=style,lw=2)
            p = track["branch"]
            if p and (data["onset_check"] or abs(p["value"]) > cfg["diagnostic_floor_D"]):
                ax.plot(p["h"],p["value"]*10**power,"o",mec="white",color=color,ms=8)
        ax.plot(0,0,"o",color="#233b51",ms=5,clip_on=False)
    handles = [Line2D([],[],color=c,lw=2.5,ls=s) for c,s in zip(colors,styles)]
    if step_show is None:
        legend_labels = [r"$g_c-\delta$", r"$g_c$", r"$g_c+\delta$"]
    else:
        mantissa, exponent = f"{step_show:g}".split("e") if "e" in f"{step_show:g}" else (str(step_show),"0")
        label = rf"{mantissa}\times10^{{{int(exponent)}}}"
        legend_labels = [f"$g_c-{label}$", r"$g_c$", f"$g_c+{label}$"]
    fig.legend(handles, legend_labels,
               frameon=False,ncol=3,loc="upper center",bbox_to_anchor=(.5,.98),fontsize=12)
    fig.text(.5,.029,("各温度使用各自的临界耦合估计。只展示小场区，纵轴量级不同。"
                      if font else "Small-field detail only. Each cut uses its own onset and vertical scale."),
             ha="center",fontsize=10,color="#425266")
    fig.savefig(out/"landscapes.png",dpi=160)
    plt.close(fig)


def sextic_diagnostic(case, scan, precision):
    """Test the predicted coefficient without subtracting a fitted polynomial."""
    rows = [r for r in precision["results"] if r["label"] == "sextic"]
    require([float(r["h"]) for r in rows] == case["sextic_fields"], "sextic field list")
    require(float(precision["T"]) == scan["T"] and
            float(precision["center"]) == scan["g_local"], "sextic center")
    a6 = scan["coefficients"]["a6"]
    require(a6 > 0, "nonpositive reference a6")
    lo, hi = case["check_range"]
    output = []
    for row in rows:
        h = float(row["h"])
        require(h > 0 and float(row["offset"]) == 0, "invalid fixed-field probe")
        with localcontext() as ctx:
            ctx.prec = 45
            scale = Decimal(row["h"])**6
            ratio = {k:float(Decimal(v)/scale) for k,v in row["D"].items()}
        require(set(ratio) == {"5-11","6-12","5-12"}, "missing precision window")
        error = max(abs(v/a6-1) for v in ratio.values())
        spread = (max(ratio.values())-min(ratio.values()))/a6
        ok = (min(ratio.values()) > 0 and error <= case["relative_a6_tolerance"] and
              spread <= case["relative_window_tolerance"])
        output.append(dict(h=h, D_over_h6=ratio, max_relative_error=error,
                           relative_spread=spread, in_range=lo<=h<=hi, passed=ok))
    tested = [r for r in output if r["in_range"]]
    require(len(tested)>=2, "missing test interval")
    return dict(a6=a6, points=output, interval_passed=all(r["passed"] for r in tested))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    run = parser.parse_args().run
    out = run.parent
    root = Path(__file__).resolve().parents[2]
    status = read(run/"status.json")
    require(status["status"] == "complete", "incomplete run")
    for name,digest in status["sha256"].items():
        require(sha256(run/name)==digest,"hash mismatch "+name)
    config_name = status["provenance"].get("config_name","ft-tc-transfer-slice.json")
    require(config_name == Path(config_name).name, "config must be a basename")
    verify_provenance(status["provenance"],root,config_name)
    cfg = status["config"]
    require(cfg==read(root/"code/configs"/config_name),"config mismatch")
    precision = read(out/"precision.json")
    require(precision["scan_status_sha256"] == sha256(run/"status.json"),"precision input")
    verify_provenance({"code_version":precision["code_version"],
                       "source_sha256":{"ft_tc_transfer_precision.py":precision["source_sha256"]},
                       "config_sha256":status["provenance"]["config_sha256"]},root,config_name)
    data = [read(run/f"T{case['T']:.6f}.json") for case in cfg["cases"]]
    corrections = []
    curves = [audit_case(cfg,c,d,corrections) for c,d in zip(cfg["cases"],data)]
    audit = {"source":sha256(Path(__file__)), "input":sha256(run/"status.json"),
             "precision":sha256(out/"precision.json"),"main_field_counts":[len(curve) for curve in curves],
             "grid_replay":corrections, "replay_source":sha256(Path(__file__).with_name("ft_tc_transfer_slice.py"))}
    for spec,scan,check in zip(cfg["cases"],data,precision["cases"],strict=True):
        if "sextic_fields" in spec:
            audit["sextic"] = sextic_diagnostic(spec,scan,check)
    with (out/"branches.csv").open("w", encoding="utf8", newline="") as f:
        output = csv.writer(f)
        output.writerow(["T","g_local","g_reference","offset","g","h_max","branch_h",
                         "branch_phi","branch_D","probe_resolution_D","probe_ratio",
                         "lower_than_floor_min_D","probe_sign_resolved"])
        for d in data:
            probes = {p["offset"]:p["D"] for p in d["probes"] if "D" in p}
            for rec in d["scans"]["fine"]["fixed_g"]:
                branch = rec["branch"] or {}
                diagnostic = probes.get(rec["offset"],{})
                small = [p["value"] for p in rec["candidates"] if 0<p["h"]<cfg["h_floor"]]
                output.writerow([d["T"],d["g_local"],d["center"],rec["offset"],rec["g"],rec["upper"],
                                 branch.get("h"),branch.get("phi"),branch.get("value"),
                                 diagnostic.get("resolution"),diagnostic.get("ratio"),
                                 min(small,default=None),diagnostic.get("resolved")])
    plot(out,cfg,data,curves)
    audit.update(status="passed",figure=sha256(out/"landscapes.png"))
    write_json(out/"audit.json",audit)
    print(audit)


if __name__=="__main__":
    main()
