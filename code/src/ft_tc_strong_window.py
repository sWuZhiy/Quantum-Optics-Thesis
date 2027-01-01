"""Two continuous temperature covers, including the beta=0 scaled limit."""
import argparse
from fractions import Fraction as F
from pathlib import Path

from ft_tc_bridge_thermal import alpha_range, cost, response, slabs
from ft_tc_enclosure import I, ZERO, fmt, quartic_box, scaled
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_low_window import threshold
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, power, provenance
from ft_tc_scale_series import mid, root
from ft_tc_sextic_box import sextic_box
from ft_tc_strong_window_cold import cold
from ft_tc_strong_window_cover import ALL, panel
from ft_tc_strong_window_more import SOURCES
from ft_tc_strong_window_nodes import DELTA, settings

CODE = (*SOURCES,"strong_window","strong_window_cold","strong_window_cover",
        "strong_window_bounds","low_peaks","low_window","scale_series","sextic_box",
        "rectangle","upper_join")
ORDER = {DELTA:("cold","root","warm","hot"),
         "0.3995":("neighbor","neighbor-root","neighbor-mid","neighbor-warm","neighbor-hot")}
SEEDS = {DELTA:(".15856589732",".15856589733"),"0.3995":(".14954350324",".14954350325")}


def shifted_margin(label,F4):
    """Required M-alpha on the shifted part only, where F4=a4<0."""
    _,a,b = settings(label)
    return a*(-F4-b)


def bracket(d,g,lo,hi,sign):
    """One crossing on an independently certified monotonicity interval."""
    l,r = scaled(lo),scaled(hi)
    def f(i):
        return (alpha_range(I(i),d)-cost(g)).sign()
    demand(f(l)==sign and f(r)==-sign,"missing crossing")
    while r-l>scaled("1e-28"):
        m = (l+r)//2
        y = f(m)
        demand(y,"thermal root precision")
        if y==sign:
            l = m
        else:
            r = m
    t = I(l,r)
    demand(response(t,d).d.sign()==-sign and quartic_box(t,d,"beta").v.lo>0,
           "non-regular crossing")
    return t


def section(label):
    d = point(label)
    cut,slope,off = settings(label)
    seam = point(".15" if label==DELTA else ".142")
    t,signs = threshold(d,SEEDS[label],-1)
    j = quartic_box(t,d,"beta")
    s = sextic_box(t,d)
    a = response(t,d)
    g = 1/(4*a.v.sqrt())
    ft = -j.d/(t*t)
    gt = -8*power(g,3)*a.d
    demand(not (s["a2"]+a.v).sign() and not s["a4"].sign() and s["a6"].lo>0 and
           ft.lo>0 and gt.hi<0 and seam.hi<t.lo<t.hi<scaled(".2"),"root conditions")
    # The declining threshold on [T_plus,T_min] is followed by a unique rise.
    span = box([".291",".292"])
    l,r = I(span.lo),I(span.hi)
    dd = response(span,d).dd
    demand(dd.hi<0 and response(l,d).d.lo>0>response(r,d).d.hi,"turn orientation")
    turn = root(span,lambda z:response(z,d).d,lambda z:response(z,d).dd)
    m = alpha_range(turn,d)
    gmin = 1/(4*m.sqrt())
    demand(gmin.hi<g.lo and turn.hi-turn.lo<scaled("1e-45"),"turn isolation")
    strips = dict(rise=slabs(scaled(".06"),span.lo,d,ZERO,"cold"),
                  fall=slabs(span.hi,scaled(".4"),d,ZERO,"hot"))
    gtest = mid((gmin+g)/2)
    tin = bracket(d,gtest,".2",".291",-1)
    tout = bracket(d,gtest,".292",".4",1)
    exit_critical = bracket(d,g,".292",".4",1)
    demand(t.hi<tin.lo<tin.hi<turn.lo<=turn.hi<tout.lo<tout.hi<exit_critical.lo,
           "exit ordering")
    return dict(delta=label,cut=fmt(cut.lo),T_start="0.06",shift_through=fmt(seam.lo),
                shift_slope=fmt(slope.lo),shift_offset=fmt(off.lo),F_bracket=signs,
                **pair(dict(T_plus=t,g_lower=g,alpha=a.v,alpha_T=a.d,a6=s["a6"],
                            F_T=ft,g_T=gt,g_min=gmin,T_min=turn,T_exit=exit_critical,
                            alpha_max=m,alpha_TT_bracket=dd)),
                continuous_example=pair(dict(g=gtest,T_entry=tin,T_exit=tout)),
                monotone=strips,zero_field=cold(label))


def assemble(folder,label,replay):
    row = section(label)
    phi = F(50,3)
    pieces = []
    for name in ORDER[label]:
        spec = ALL[name]
        demand(spec.label==label and F(spec.b1)==phi>F(spec.b0),"thermal seam")
        phi = F(spec.b0)
        piece = panel(folder,name,replay)
        print(label,name,piece["summary"]["bands"],piece["summary"]["cells"],flush=True)
        pieces.append(piece)
    demand(phi==0 and F(pieces[0]["spec"]["b0"])==1/F(row["shift_through"]) and
           pieces[-1]["spec"]["mode"]=="hot","missing thermal coverage")
    row.update(panels=pieces)
    return row


def run(folder):
    paths = [folder/f"window-{name}.json" for names in ORDER.values() for name in names]
    source = provenance(CODE,paths)
    rows = [assemble(folder,label,True) for label in ORDER]
    demand(source["hashes"]==provenance(CODE,paths)["hashes"],"source drift")
    return dict(**source,passed=True,sections=rows,replay="recomputed two edge nodes per panel",
                scope="Global far-field x>=cut from .06. On the shifted part the upper "
                      "comparison is alpha+slope*(-a4-offset), otherwise alpha. At and "
                      "above T_plus every x>0 has R<alpha. The lower global optimizer "
                      "requires a separate interior-field proof. Local a4 signs cover T>=0.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
