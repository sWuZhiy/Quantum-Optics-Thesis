"""Upper onset order. Section markers are verified separately from the dashed guide."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from ft_tc_enclosure import I, S, scaled, quartic_box
from ft_tc_global_report import ROOT, OLD, sha
from ft_tc_open_trace import demand

HERE = ROOT/"results/runs/2027-01-01-ft-tc-upper"
SECTIONS, CERT = HERE/"sections.json", OLD/"certificate.json"


def interval(pair):
    return I(*map(scaled, pair))


def mid(z):
    return (z.lo + z.hi)/(2*S)


def load():
    doc = json.loads(SECTIONS.read_bytes())
    demand((doc["J"], doc["omega"], doc["seed"]) == ("-0.2", "1", None), "model drift")
    for k, v in doc["hashes"].items():
        demand(sha(ROOT/k)==v, "source drift " + k)
    demand(doc["hashes"][CERT.relative_to(ROOT).as_posix()]==sha(CERT), "wrong root certificate")
    csv = (ROOT/doc["csv"]).read_bytes().replace(b"\r\n", b"\n")
    demand(hashlib.sha256(csv).hexdigest()==doc["csv_lf"], "bracket table drift")
    peak = json.loads(CERT.read_bytes())["folds"]["peak"]
    d, t = interval(peak["delta"]), interval(peak["T"])
    demand(interval(peak["local"]["a6"]).lo>0 and interval(peak["second"]).lo>0
           and interval(peak["normal_partial"]).hi<0, "unverified fold")
    demand(not quartic_box(t,d).v.sign() and not quartic_box(t,d).d.sign(), "fold position")
    points, markers = {}, []
    expected = [120,150,200,213,250,300,350,380,390]
    for row,n in zip(doc["rows"],expected,strict=True):
        x,y = I(scaled(row["delta"])),interval(row["T"])
        demand(x.lo==n*S//1000 and interval(row["a6"]).lo>0 and y.hi<t.lo, "root mismatch")
        signs = [quartic_box(I(v), x, "beta").v.sign() for v in (y.lo,y.hi)]
        demand(signs==[-1,1], "unresolved temperature root")
        der = interval(row["curve_slope"])
        demand(der.sign()==(d-x).sign(), "bad tangent")
        if row["historical"]:
            prior = interval(row["historical"])
            demand(prior.lo<y.lo<y.hi<prior.hi, "earlier bracket")
            markers.append(mid(x))
        points[mid(x)] = (mid(y),mid(der))
        if n==213:
            gap = mid(t-y)
    demand(len(markers)==7 and gap>0, "missing historical data")
    points[mid(d)] = (mid(t),0.)
    return points,markers,mid(d),mid(t),gap


def curve(points,dp):
    def spline():
        xs = sorted(points)
        ys, slopes = zip(*(points[x] for x in xs))
        return CubicHermiteSpline(xs,ys,slopes,extrapolate=False)
    initial = spline()
    # Extra points only for numerical illustration, with a denser right edge.
    for i in [*range(120,350,5),*range(350,390,2)]:
        x = i/1000
        if x in points:
            continue
        d = I(i*S//1000)
        t = I(scaled(f"{float(initial(x)):.17g}"))
        for _ in range(6):
            f = quartic_box(t,d,"beta")
            deriv = -f.d/(t*t)
            demand(deriv.lo>0,"wrong thermal derivative")
            if f.v.mag()<=scaled("1e-14"):
                break
            proposal = t-f.v/deriv
            t = I((proposal.lo+proposal.hi)//2)
        else:
            raise ArithmeticError("unconverged illustrative contour")
        slope = -quartic_box(t,d).d/deriv
        points[x] = mid(t),mid(slope)
    result = spline()
    xx = np.linspace(.12,.39,10001)
    demand(np.all(result(xx,1)*(dp-xx)>0),"unexpected turn in interpolated contour")
    print(len(points),"Hermite nodes, seven historical cuts checked",flush=True)
    return result


def plot(output):
    import matplotlib as mpl
    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FormatStrFormatter

    points,markers,dp,tp,gap = load()
    contour = curve(points,dp)
    fonts = ("Microsoft YaHei","PingFang SC","Noto Sans CJK SC","Source Han Sans SC","SimHei")
    avail = {f.name for f in font_manager.fontManager.ttflist}
    font = next((s for s in fonts if s in avail),None)
    demand(font,"Chinese font required")
    ink, muted, warm, cool, tip = "#152F43","#466073","#B54616","#126E75","#592C8A"
    mpl.rcParams.update({"font.family":[font,"DejaVu Sans"],"mathtext.fontset":"dejavusans",
                         "font.size":12,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":muted,"ytick.color":muted,"axes.edgecolor":"#A8BCC1"})
    fig = plt.figure(figsize=(14.5,8),facecolor="white")
    fig.text(.056,.91,"上支三临界线先升后降，峰顶靠近纵场 0.213",fontsize=22,weight="bold")
    fig.text(.057,.85,r"在每个纵场 $\Delta$ 和温度 $T$ 下逐渐增大耦合 $g$，颜色表示首次进入超辐射相时的相变阶数。",fontsize=13,color=muted)
    fig.text(.952,.914,r"$J=-0.2\quad\omega=1$",fontsize=14,color=muted,ha="right")
    left = fig.add_axes([.086,.208,.438,.515])
    right = fig.add_axes([.644,.208,.32,.515])
    left.set_title("A   上支全区",loc="left",weight="bold",pad=14)
    right.set_title("B   拱顶附近放大",loc="left",weight="bold",pad=14)

    def draw(ax,xrange,yrange,selected):
        x = np.sort(np.r_[np.linspace(*xrange,1101),selected,dp])
        y = contour(x)
        ax.set_xlim(*xrange)
        ax.set_ylim(*yrange)
        ax.set_facecolor("#DDF1F2")
        ax.fill_between(x,yrange[0],y,lw=0,color="#FCE7CD")
        ax.grid(axis="y",color="white",lw=1.15)
        ax.plot(x,y,ls=(0,(4,3)),color=ink,lw=1.8)
        ax.plot(selected,contour(selected),"o",ms=8.3,mfc="white",mec=warm,mew=2.2,zorder=4,clip_on=False)
        ax.plot(dp,tp,"*",ms=19,mew=1,mfc=tip,mec="white",zorder=5)
        ax.tick_params(length=0,pad=7,labelsize=10.5)
        ax.set_xlabel(r"纵场 $\Delta$",labelpad=10)
        for sp in ax.spines.values():
            sp.set_visible(False)

    draw(left,(.12,.39),(.185,.26),markers)
    left.set_ylabel(r"温度 $T$",labelpad=10)
    left.set_yticks([.185,.20,.215,.23,.245,.26])
    left.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    left.set_xticks([.12,.15,.20,.25,.30,.35,.39])
    left.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    left.text(.222,.220,"一级相变",ha="center",fontsize=16,color=warm,weight="bold")
    left.text(.351,.249,"连续相变",ha="center",fontsize=14,color=cool,weight="bold")
    left.annotate("见图 B",(dp,tp),(.235,.240),fontsize=11.5,color=tip,
                  arrowprops=dict(arrowstyle="->",shrinkB=10,color=tip,lw=1.2,connectionstyle="arc3,rad=-.23"))

    draw(right,(.193,.233),(.25691,.25763),[.20])
    right.set_xticks([.195,.20,.21,.22,.23])
    right.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    right.set_yticks(np.arange(.2570,.25761,.0001))
    right.yaxis.set_major_formatter(FormatStrFormatter("%.4f"))
    right.text(dp,.257566,fr"峰顶  $({dp:.8f},\,{tp:.8f})$",color=tip,fontsize=11,ha="center")
    right.annotate(r"主截面 $\Delta=0.20$",(.2,points[.2][0]),(.194,.257426),fontsize=10.7,color=warm,
                   arrowprops=dict(arrowstyle="->",shrinkB=8,color=warm,lw=1.1))
    label = r"$\Delta=0.213$ 的变阶温度"+"\n比峰顶低 $"+f"{gap*1e11:.3f}"+r"\times10^{-11}$"
    right.text(.213,.257083,label,color=tip,fontsize=11.8,linespacing=1.6,ha="center",va="center",
               bbox=dict(boxstyle="round,pad=.55",fc="#fffcf8",ec="none"))
    handles = [
        Line2D([],[],marker="o",ls="",mec=warm,mew=2,mfc="white",ms=8,label="七个纵场截面上的三临界点"),
        Line2D([],[],marker="*",ls="",color=tip,ms=15,label="上支峰顶"),
        Line2D([],[],ls=(0,(4,3)),color=ink,lw=1.8,label=r"求解 $a_4=0$ 后插值得到的边界示意"),
    ]
    fig.legend(handles=handles,loc="lower center",ncol=3,frameon=False,fontsize=11.8,
               bbox_to_anchor=(.511,.015),columnspacing=3)
    meta = {k:sha(v) for k,v in (("Script",Path(__file__)),("Sections",SECTIONS),("Certificate",CERT),
                                ("Enclosure",Path(__file__).with_name("ft_tc_enclosure.py")))}
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=145,metadata=meta)
    plt.close(fig)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",required=True,type=Path)
    target = cli.parse_args().output
    if target.exists():
        raise FileExistsError(target)
    plot(target)
