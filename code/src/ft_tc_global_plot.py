"""Widths of first-order components in two different fold projections."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.ticker import LogFormatterMathtext

RUNS = Path(__file__).resolve().parents[2]/"results/runs"
CERT = Path("2027-01-01-ft-tc-enclosure/certificate.json")
STUDY = Path("2027-01-01-ft-tc-global")


def need(test, reason):
    if not test:
        raise ValueError(reason)


def box(pair):
    a,b = map(Q, pair)
    need(a <= b, "reversed interval")
    return a,b


def mid(pair):
    return sum(box(pair))/2


def check_global(rows, label, temps, fields):
    """Verify recorded bounds and coverage. This does not re-run the solver."""
    matches = [r for r in rows if r["source_label"] == label and
               box(r["T"]) == box(temps) and box(r["delta"]) == box(fields)]
    need(len(matches) == 1, "missing or duplicate root verification")
    r, = matches
    need(r["mode"] == "root" and Q(r["h0"]) == 0, "root not covered from zero")
    a = -box(r["local"]["a2"])[1]
    lo,hi = box(r["local"]["a4"])
    need(a > 0 and lo <= 0 <= hi and box(r["local"]["a6"])[0] > 0, "root signs")
    edge = Q(0)
    for tile in r["tiles"]:
        left,right = box(tile["x"])
        need(edge == left < right, "gap in field range")
        vals = tile["lower"]
        if tile["method"] == "schur":
            need(set(vals) == {"W","shift","trace","det"} and
                 all(Q(v)>0 for v in vals.values()), "invalid Schur bound")
        else:
            need(tile["method"] == "periodic" and Q(vals)>0, "invalid trace bound")
        edge = right
    need(edge == Q(r["x_end"]) <= 2 and edge >= 1/(4*a)**2, "missing far-field cutoff")


def width(line):
    """Verify the sign cover, both root boxes and the recorded difference."""
    edge,end = box(line["span"])
    sign = line["left"]
    seen = []
    for tile in line["tiles"]:
        a,b = box(tile["span"])
        need(edge == a < b, "gap on parameter line")
        edge = b
        if tile["method"] == "monotone":
            dl,du = box(tile["derivative"])
            need(tile["left"] == sign and (dl > 0 or du < 0), "monotonicity lost")
            if "root" in tile:
                l,h = box(tile["root"])
                need(a <= l < h <= b and tile["right"] == -sign and
                     (dl>0) == (sign<0), "bad root bracket")
                seen.append((l,h))
                sign = -sign
            need(tile["right"] == sign, "inconsistent sign")
        else:
            lo,hi = box(tile["range"])
            need(tile["method"] == "Taylor" and (lo>0 if sign==1 else hi<0), "Taylor sign")
        need(tile.get("sign",sign) == sign, "inconsistent tile")
    need(edge == end and line["left"] == line["right"] == sign == 1, "incomplete span")
    need(seen == [box(r["bracket"]) for r in line["roots"]] and
         [r["orientation"] for r in line["roots"]] == [-1,1], "expected two roots")
    (l,L),(r,R) = seen
    need(L < r and (L,r) == box(line["negative"]) and
         (r-L,R-l) == box(line["width"]), "wrong negative interval")
    return mid(line["width"])


def panel(cert, data, stage, digest):
    peak = stage == "continuous"
    group,fold,key = ("lines","peak","T") if peak else ("pocket","touch","delta")
    need(data["stage"] == stage and data["sha256"]["results/runs/"+CERT.as_posix()] == digest,
         "different zero-field certificate")
    need(data["J"] == cert["J"] == "-0.2" and data["omega"] == cert["omega"] == "1",
         "inconsistent model")
    f = cert["folds"][fold]
    rows = data["rows"]
    check_global(rows,fold,f["T"],f["delta"])
    need(box(f["negative_witness"])[1]<0<box(f["upper_face_support"])[0] and
         box(f["tangent_faces"][0])[1]<0<box(f["tangent_faces"][1])[0] and
         box(f["second"])[0]>0, "unverified fold")
    if peak:
        need(box(f["normal_partial"])[1]<0 and f["tangent"]=="delta", "peak orientation")
        coeff = 2/math.sqrt(mid(f["kappa"]))
    else:
        need(box(f["normal_partial"])[0]>0 and f["tangent"]=="beta", "touch orientation")
        coeff = 2*math.sqrt(2*mid(f["normal_partial"])/mid(f["T_second_at_fold"]))
    ref = mid(f[key])
    points = []
    for line in cert[group]:
        if not line["roots"]:
            continue
        need(line["variable"] == ("delta" if peak else "T"), "wrong projection")
        fixed = line[key]
        w = width(line)
        for root in line["roots"]:
            args = ([fixed]*2, root["bracket"])
            check_global(rows,group,*(args if peak else args[::-1]))
        need(Q(fixed) < box(f[key])[0], "wrong side of fold")
        # Subtract the exact decimals before converting small distances to float.
        s = float(ref-Q(fixed))
        points.append((s,float(w),fixed,100*(float(w)/(coeff*math.sqrt(s))-1)))
    fixed = (".247 .253 .255 .256 .257 .2572 .257474117" if peak
             else ".4001 .4002 .40024 .40025851").split()
    need(sorted(Q(p[2]) for p in points) == sorted(map(Q,fixed)), "different sections")
    return float(ref),coeff,sorted(points)


def draw(panels, out, metadata):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ("Microsoft YaHei","Noto Sans CJK SC","SimHei") if f in fonts),None)
    def tr(zh,en):
        return zh if font else en

    ink,gray,rust = "#15344a","#465f70","#a84724"
    plt.rcParams.update({"font.family":[font,"DejaVu Sans"] if font else ["DejaVu Sans"],
                         "axes.spines.right":False,"axes.spines.top":False,
                         "axes.edgecolor":"#b7c7d4","axes.labelcolor":ink,"text.color":ink,
                         "xtick.color":gray,"ytick.color":gray,"axes.unicode_minus":False,
                         "font.size":11})
    fig = plt.figure(figsize=(13.5,8.0))
    gs = fig.add_gridspec(2,2,left=.082,right=.97,bottom=.118,top=.827,
                          height_ratios=[1.65,1],wspace=.29,hspace=.48)
    for i,(ref,k,points) in enumerate(panels):
        peak = i == 0
        color = "#086b74" if peak else "#465c99"
        name = tr("拱顶附近，固定温度看纵场宽度","Field width near the upper peak") if peak else tr(
            "低温切触附近，固定纵场看温区宽度","Temperature width near low-T tangency")
        symbol,coord = (r"$W_\Delta$",r"T_p-T") if peak else (r"$W_T$",r"\Delta_t-\Delta")
        reference = r"T_p" if peak else r"\Delta_t"
        ax = fig.add_subplot(gs[0,i])
        fig.text(ax.get_position().x0,.928,("(a)  " if peak else "(b)  ")+name,
                 fontsize=15,weight="bold",color=color)
        fig.text(ax.get_position().x0,.875,
                 rf"$ {reference} \approx {ref:.10f}$" + "      " +
                 tr("理论首项 ","Leading term ")+rf"$ W_0={k:.5f}\sqrt{{s}}$",color=gray)
        xx = [v[0] for v in points]
        yy = [v[1] for v in points]
        lim = (xx[0]/2, xx[-1]*1.9)
        ax.loglog(lim,[k*math.sqrt(s) for s in lim],ls="--",color=rust,lw=1.7)
        ax.scatter(xx,yy,s=48,color=color,edgecolors="white",linewidths=1,zorder=5)
        ax.grid(which="major",lw=.7,color="#e0e8ed")
        ax.set(xlim=lim,xlabel=rf"$s={coord}$",ylabel=symbol)
        ax.tick_params(which="both",length=0,pad=4)
        ticks = list(range(math.ceil(math.log10(lim[0])),math.floor(math.log10(lim[1]))+1))
        ax.set_xticks([10.**e for e in ticks])
        ax.xaxis.set_major_formatter(LogFormatterMathtext())
        ax.minorticks_off()
        tab = fig.add_subplot(gs[1,i])
        tab.set(xlim=(0,1),ylim=(0,1))
        tab.set_axis_off()
        for x,title in ((0,r"$T$" if peak else r"$\Delta$"),(.26,symbol),
                        (.51,tr("偏差","Diff.")+r"  $\delta=100(W/W_0-1)$  (%)")):
            tab.text(x,1.01,title,ha="left",va="bottom",fontsize=10.7,weight="bold")
        scale = max(abs(p[3]) for p in points)
        base = .803 if peak else .525
        for j,(_,w,fixed,dev) in enumerate(points):
            y = .90 - .133*j
            tab.axhline(y+.067,color="#d9e3e9",lw=.65)
            tab.text(0,y,fixed,va="center",fontsize=10)
            tab.text(.26,y,format(w,".5g" if w>=1e-4 else ".8f"),va="center",fontsize=10)
            tip = base+.27*dev/scale
            tab.plot([base,tip],[y,y],lw=4,color=color,solid_capstyle="butt")
            tab.plot(base,y,"|",color=gray,ms=8,mew=1)
            label = r"$|\delta|<0.001$" if abs(dev)<.001 else f"{dev:+.3f}"
            tab.text(.99,y,label,va="center",ha="right",color=color,fontsize=10.1)
    fig.text(.045,.043,tr("实点为两根间的一级起始宽度，虚线为转折处的理论首项。各截面均按增大耦合判阶。表中宽度取根框中点差，两列偏差条分别按本列最大绝对偏差缩放。",
                          "Dots show first-order widths between verified roots. Dashes show the leading term. Log axes. Each section varies the coupling independently."),
             fontsize=10,color=gray)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=156,metadata=metadata)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    ap.add_argument("--runs",type=Path,default=RUNS)
    args = ap.parse_args()
    raw = (args.runs/CERT).read_bytes()
    cert = json.loads(raw)
    meta = {"Certificate":sha256(raw).hexdigest(),"Source":sha256(Path(__file__).read_bytes()).hexdigest()}
    panels = []
    for stage in ("continuous","touch"):
        raw = (args.runs/STUDY/(stage+".json")).read_bytes()
        meta[stage] = sha256(raw).hexdigest()
        panels.append(panel(cert,json.loads(raw),stage,meta["Certificate"]))
    draw(panels,args.output,meta)
