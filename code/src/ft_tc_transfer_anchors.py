"""Compare audited FT-TC anchors without interpolating a global boundary."""
import argparse
import csv
from pathlib import Path

import numpy as np

from ft_tc_main_slice import sha256, write_json
from ft_tc_normal_curvature import normal_curvature
from ft_tc_transfer_report import read, require, replay_minima


def summarize_case(spec, data, audit, cfg):
    """Collect resolved probes separately from the zero-depth center."""
    center = data["center"]
    eq = data["scans"]["fine"]["equal"]["best"]
    coeff = data["coefficients"]
    probes = data["probes"]
    floor = cfg["diagnostic_floor_D"]
    require([r["offset"] for r in probes] == spec["probes"], "probe list")
    require(all("D" in p for p in probes), "unresolved branch")
    sides = [p for p in probes if p["offset"] != 0]
    require(all(p["D"]["resolved"] and p["offset"]*p["D"]["values"]["main"] < 0
                for p in sides), "unresolved sign")
    for scan in data["scans"].values():
        for row in scan["fixed_g"]:
            if row["offset"] == 0 and spec["center"] == "onset":
                # At coexistence the offset from the fine-window center in
                # another window belongs in the registered method spread.
                crossing = next(p for p in probes if p["offset"] == 0)
                require(row["branch"] is not None and
                        abs(row["branch"]["value"]) <= crossing["D"]["resolution"] and
                        row["best"]["value"] >= min(0.,row["branch"]["value"])-floor,
                        "unresolved competing state at coexistence")
            elif row["offset"] <= 0:
                require(row["best"]["value"] >= -floor, "lower branch at or below reference")
            else:
                require(row["branch"] and row["branch"]["value"] < -floor,
                        "missing positive-side minimum")
    jump = None
    if spec["center"] == "onset":
        require(eq["kind"]=="interior" and coeff["a4"]<0 and
                data["onset_check"]["depth"]["resolved"], "unresolved onset depth")
        require(min(p["offset"] for p in sides)<0<max(p["offset"] for p in sides),
                "missing sign reversal")
        crossing = next(p for p in probes if p["offset"]==0)
        require(abs(crossing["D"]["values"]["main"])<floor, "unresolved crossing")
        jump = crossing["tracks"]["fine"]["phi"]
        kind = "first_order"
    else:
        require(data["g_local"] == center and
                all(s["equal"]["best"]["value"] >= center for s in data["scans"].values()),
                "lower finite-field equality")
        if "sextic_fields" in spec:
            require(audit["sextic"]["interval_passed"] and abs(coeff["a4"]) < 1e-12
                    and coeff["a6"]>0, "sextic test not passed")
            kind = "tricritical_candidate"
        else:
            require(coeff["a4"] > 0, "nonpositive quartic")
            kind = "continuous"
    row = {"T":data["T"], "type":kind, "g_reference":center, "g_local":data["g_local"],
           "depth":data["g_local"]-center, "jump_if_resolved":jump, "a4":coeff["a4"],
           "a6":coeff["a6"], "min_probed_sign_ratio":min(p["D"]["ratio"] for p in sides)}
    positive = [(p["offset"],p["tracks"]["fine"]["phi"]) for p in sides if p["offset"]>0]
    return row, sorted(positive)


def plot(out, model, rows, positives):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib import font_manager
    from matplotlib.ticker import FormatStrFormatter, FixedLocator, NullFormatter

    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((s for s in ["Microsoft YaHei","Noto Sans CJK SC","SimHei"] if s in fonts),None)
    if font:
        plt.rcParams["font.family"] = [font, "DejaVu Sans"]
    def caption(zh,en):
        return zh if font else en

    navy, rust, blue, gold, gray = "#16314b","#b8452b","#1171a1","#bc7800","#60778a"
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,
                         "axes.edgecolor":"#b1c1ce","xtick.color":navy,"ytick.color":navy,
                         "axes.labelcolor":navy,"font.size":11})
    fig,(a,b) = plt.subplots(1,2,figsize=(12,5.2),gridspec_kw={"width_ratios":[1.18,1]})
    fig.subplots_adjust(left=.09,right=.975,top=.795,bottom=.21,wspace=.27)
    fig.text(.09,.93,caption("有限温超辐射相界","Finite-temperature superradiant onset"),
             fontsize=17,color=navy,weight="bold")
    fig.text(.975,.93,r"$J=-0.2\qquad\Delta=0.2\qquad\omega=1$",ha="right",color=gray)
    for ax,title in zip((a,b),[caption(f"{len(rows)} 个温度的相界估计",f"Boundary estimates at {len(rows)} temperatures"),
                               caption("从超辐射侧接近阈值","Approach from the superradiant side")]):
        ax.set_title(title,loc="left",color=navy,pad=12,fontsize=13)
        ax.grid(axis="y",color="#e4ebef",lw=.9)
        ax.set_axisbelow(True)
    ts = np.linspace(rows[0]["T"],rows[-1]["T"],401)
    local = [normal_curvature(float(t),*model,0.)["g_local"] for t in ts]
    a.plot(ts,local,"--",color=gray,lw=1.6,label=caption("局部失稳","Local instability"))
    types = {"first_order":("o",rust,caption("一级交叉","First order")),
             "continuous":("s",blue,caption("连续起始","Continuous")),
             "tricritical_candidate":("*",gold,caption("三临界候选","Tricritical candidate"))}
    for kind,(marker,color,label) in types.items():
        group = [r for r in rows if r["type"]==kind]
        x = [r["T"] for r in group]
        y = [r["g_reference"] for r in group]
        if kind == "first_order":
            a.vlines(x,y,[r["g_local"] for r in group],color=rust,lw=1.6)
        a.scatter(x,y,color=color,s=195 if marker=="*" else 63,marker=marker,
                  edgecolor="white",lw=.8,zorder=4,label=label)
    a.set_xticks([.245,.250,.255,.260,.265])
    a.set(xlabel=r"$T$",ylabel=r"$g$",xlim=(.244,.266))
    a.yaxis.set_major_formatter(FormatStrFormatter("%.4f"))
    a.legend(frameon=False,fontsize=9.5,loc="upper right")
    continuous = iter([(blue,"s"),("#594da2","o"),("#16806c","^")])
    for r in (r for r in rows if r["type"]!="first_order"):
        c,m = (gold,"*") if r["type"]=="tricritical_candidate" else next(continuous)
        temp=r["T"]
        points = positives[temp]
        x,y = zip(*points)
        label = r"$T^*\simeq0.2572636$" if m=="*" else f"T = {temp:.3f}"
        b.plot(np.array(x)*1e6,y,marker=m,color=c,ls="-",lw=1.4,ms=11 if m=="*" else 6,
               label=label)
    b.set(xscale="log",yscale="log",xlabel=r"$(g-g_{\rm ref})\times10^6$",
          ylabel=r"$|\varphi|$",xlim=(.1,28),ylim=(.005,.069))
    for axis,ticks in [(b.xaxis,[.2,.5,1,2,5,10,20]),(b.yaxis,[.008,.01,.02,.03,.04,.06])]:
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_major_formatter(FormatStrFormatter("%g"))
        axis.set_minor_formatter(NullFormatter())
    b.legend(frameon=False,fontsize=9.5,loc="lower right")
    fig.text(.09,.042,caption("左图虚线由零场解析响应给出。右图采用双对数坐标，连线仅引导视线，各温度使用各自的阈值。",
             "The dashed line is the analytic local threshold. Right panel uses log scales and separate thresholds."),
             color=gray,fontsize=10)
    fig.savefig(out/"anchors.png",dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batches",nargs="+",type=Path,required=True)
    args = parser.parse_args()
    require(len(args.batches) in (3,4), "expected the three anchor batches and optional refinement")
    out = args.batches[-1]
    rows, positives, model = [], {}, None
    sources = {}
    for folder in args.batches:
        run = folder/"run"
        audit,status = read(folder/"audit.json"),read(run/"status.json")
        require(audit["status"]==status["audit"]=="passed" and status["status"]=="complete",
                "unaudited batch")
        require(audit["input"]==sha256(run/"status.json") and
                audit["precision"]==sha256(folder/"precision.json"),"changed batch")
        sources[folder.name]=sha256(folder/"audit.json")
        cfg = status["config"]
        params = (cfg["J"],cfg["Delta"],cfg["omega"])
        require(model is None or model==params,"incompatible parameters")
        model=params
        for case in cfg["cases"]:
            file = run/f"T{case['T']:.6f}.json"
            require(status["sha256"][file.name]==sha256(file),"changed case")
            data=read(file)
            replay_minima(data,cfg["diagnostic_floor_D"])
            row,positive=summarize_case(case,data,audit,cfg)
            require(row["T"]==case["T"] and row["T"] not in positives,"temperature mismatch")
            rows.append(row)
            positives[row["T"]]=positive
    rows.sort(key=lambda r:r["T"])
    require(len(rows)==2*len(args.batches), "expected two distinct temperatures per batch")
    with (out/"anchors.csv").open("w",encoding="utf8",newline="") as f:
        table=csv.DictWriter(f,fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)
    plot(out,model,rows,positives)
    write_json(out/"anchors-inputs.json",{"audit_sha256":sources,"source_sha256":sha256(__file__),
               "normal_solver_sha256":sha256(Path(__file__).with_name("ft_tc_normal_curvature.py")),
               "csv_sha256":sha256(out/"anchors.csv"),"png_sha256":sha256(out/"anchors.png")})


if __name__ == "__main__":
    main()
