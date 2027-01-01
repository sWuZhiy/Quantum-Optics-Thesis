"""Continuous reentrant window: global optimum, temperature profile and fold laws."""
import argparse
from pathlib import Path

from ft_tc_bridge_thermal import response, cost, alpha_range
from ft_tc_enclosure import I, S, ONE, Jet, fmt, quartic_box
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_open_trace import demand
from ft_tc_scale_field import point, box, power, pm, provenance
from ft_tc_scale_series import root, mid
from ft_tc_sextic_box import sextic_box
from ft_tc_strong_window import CODE, bracket
from ft_tc_strong_window_cover import audit, ALL
from ft_tc_upper_join import verified

T = box([".289",".294"])
BETA = T.inv()
UP = point("1e-6")
X = point(".0004")
XB = point(".0001")
H = point(".32")
R = H*H
RAD = point(".09")
LOG = point(".41")
POWER = (I(T.hi)*LOG,LOG*(1+I(BETA.hi)/RAD),2*LOG*power(I(BETA.hi),3)/(RAD*RAD))
PROBES = ("1e-6","1e-7","1e-8")


def contour(d):
    """Separate the continuation of the real zero-field Perron eigenvalue."""
    bl,bh = I(BETA.lo),I(BETA.hi)
    l,r = bl-RAD,bh+RAD
    w,v = (-bl*(point(".4")+d/2)).exp(),(-bl*d).exp()
    move = w*((point(".6")*RAD).exp()-1)+v*((d*RAD).exp()-1)
    z = r*H/2
    dynamic = z.exp()+(-z).exp()-2
    heff = H*r/l
    def extra(e):
        return (l*((e*e+heff*heff).sqrt()-e)/2).exp()-1
    coupling2 = extra(point(".8")+d)+(-2*l*d).exp()*extra(point(".8")-d)
    radius = point(".33")
    margin = (radius-move)*(1-radius-dynamic)-coupling2
    demand((1-v-2*radius).lo>0 and (radius-move).lo>0 and margin.lo>0 and
           ((1-radius)*LOG.exp()).lo>S,"analytic disk")
    return pair(dict(radius=radius,beta=RAD,h=H,log=LOG,move=move,D=dynamic,B2=coupling2,
                     margin=margin))


def exterior(row):
    """Turn the Schur signs in the warm cells into an eigenvalue separation."""
    panel = row["panels"][-2]
    spec = ALL[panel["name"]]
    demand(spec.mode=="warm" and spec.label==row["delta"] and spec.end=="1.6" and
           spec.schur==".60" and audit(spec,panel["coverage"])==panel["summary"],"source")
    b0,r = spec.geometry()
    b = I(BETA.hi)
    m,g = box(row["alpha_max"]),box(row["g_min"])
    loss = m-cost(g+UP)
    rows = []
    limits = {k:[] for k in ("W","det","ring","F")}
    for item in panel["coverage"]:
        beta = b0+r*box(item["s"])
        if beta.hi<BETA.lo or beta.lo>BETA.hi:
            continue
        a,z = item["cells"]
        demand(a["x"]==["0","0.6"],"Schur cell")
        demand(z["x"]==["0.6","1.6"],"trace cell")
        limits["W"].append(point(a["schur"]["W"]))
        limits["det"].append(point(a["schur"]["det"]))
        limits["ring"].append(point(z["ring"]))
        limits["F"].append(point(item["checks"]["positive"])/b)
    W,det,ring,f = [I(min(x.lo for x in limits[k])) for k in ("W","det","ring","F")]
    tw = point("2.7")
    gap = W/tw
    edges = [X,point(".01"),point(".1"),point(".3"),point(".6")]
    for start,end in zip(edges,edges[1:]):
        L = (b*m*end).exp()
        y = b*end.sqrt()/2
        b2 = 2*(y.exp()+(-y).exp()-2)
        coeff = det/(tw*tw*power(L,6)*(2*L-1))
        schur = coeff*start/((1+2*b2/(gap*gap))*L*b)
        moving = gap/(2*L*b*end)
        demand(min(schur.lo,moving.lo)>loss.hi,"quantitative Schur bound")
        rows.append(pair(dict(start=start,end=end,schur=schur,moving=moving)))
    end = point(spec.end)
    ratio = ring/(3*b*end*(3*b*m*end).exp())
    tail = 16*power(cost(g+UP),2)*end
    demand(ratio.lo>loss.hi and tail.lo>S and f.lo>0,"distal bound")
    return dict(**pair(dict(F_min=f,W=W,det=det,ring=ring,trace_gap=ratio,
                            tail=tail,loss=loss)),bands=rows)


def tail(x,j=0,start=4,second=False):
    """Bound an x derivative of order one or two after terms <start."""
    y = I(x.hi)/R
    demand(y.hi<S and 0<=j<=2 and start in (3,4),"Taylor tail")
    if second:
        demand(start==4,"second derivative index")
        return POWER[j]*y*y*(12-16*y+6*y*y)/(power(R,2)*power(1-y,3))
    return POWER[j]*power(y,start-1)*(start-(start-1)*y)/(R*power(1-y,2))


def convexity(row,outer):
    """Uniform strict convexity in x; strict T convexity of D_x near its zero."""
    d = point(row["delta"])
    f = box(outer["F_min"])
    loss = box(outer["loss"])
    bands = []
    for i in range(10):
        h = (T.hi-T.lo)//10
        t = I(T.lo+h*i,T.lo+h*(i+1))
        v = I(sextic_box(t,d)["a6"].mag())
        a = response(t,d)
        j = quartic_box(t,d,"beta")
        beta = t.inv()
        ftt = I((j.dd*power(beta,4)+2*j.d*power(beta,3)).mag())
        dxx = 2*f-6*v*X-tail(X,second=True)
        slope = 2*f*XB-3*v*XB*XB-tail(XB)-loss
        temp = -a.dd-2*ftt*XB-tail(XB,2,start=3)
        demand(min(dxx.lo,slope.lo,temp.lo)>0,"well or temperature shape")
        bands.append(pair(dict(T=t,Dxx=dxx,Dx_end=slope,DxTT=temp,a6=v,Ftt=ftt)))
    demand(bands[-1]["T"][-1]==T.pair()[-1],"temperature seam")
    return bands


def third(t,d):
    """Differentiate the exact first temperature derivative twice more."""
    beta = Jet(t,ONE).inv()
    A,C = d+point(".8"),point(".8")-d
    w,v = (-beta*A/2).exp(),(-beta*d).exp()
    dw,dv = beta*beta*w*A/2,beta*beta*v*d
    disc = ((1-v)*(1-v)+4*w*w).sqrt()
    b = 2*w/(1-v+disc)
    db = ((1-b*b)*dw+b*dv)/disc
    lam = 1+w*b
    def J(e):
        p = (-beta*e).exp()
        return (1-p)/e,-beta*beta*p
    y,dy = J(A)
    m,dm = J(d)
    r,dr = J(C)
    num = y+2*b*w*m+b*b*v*v*r
    dn = dy+2*((db*w+b*dw)*m+b*w*dm)+2*b*v*(db*v+b*dv)*r+b*b*v*v*dr
    z = (dn-num*(2*(dw*b+w*db)/lam+2*b*db/(1+b*b)))/(4*lam*lam*(1+b*b))
    check = response(t,d)
    demand(not (z.v-check.d).sign() and not (z.d-check.dd).sign(),"Kubo derivative")
    return z.dd


def coefficients(t,d):
    a = response(t,d)
    f = quartic_box(t,d,"beta")
    v = sextic_box(t,d)["a6"]
    dt = point("1e-9")
    demand(T.lo<=t.lo and (t+dt).hi<=T.hi,"local step")
    v1 = sextic_box(t+dt,d)["a6"]
    vt = (v1-v)/dt+pm(dt*POWER[2]/(2*power(R,3)))
    return a,f.v,-f.d/(t*t),v,vt


def asymptotic(row):
    d = point(row["delta"])
    tm,g = box(row["T_min"]),box(row["g_min"])
    a,f,ft,v,vt = coefficients(tm,d)
    c = 1/(8*power(g,3))
    width = (-2*c/a.dd).sqrt()
    height = a.v*c/(2*f)
    peak = -c*ft/(a.dd*f)
    ttt = third(tm,d)
    middle = ttt*width*width/(6*a.dd)
    signal = -a.v*a.dd/(16*f)
    delay = ft/(8*f)-ttt/(24*a.dd)
    # At fixed T_m use the exact identity alpha_T=0.
    direction = 2*ft-3*I(vt.mag())*XB-tail(XB,1)/XB
    demand(a.dd.hi<0 and ft.lo>0 and direction.lo>0 and height.lo>0,"peak orientation")
    demand(not (height-4*width*width*signal).sign() and
           not (peak-middle-4*width*width*delay).sign(),"eliminate the coupling")
    return dict(F=f,Ft=ft,a6=v,a6_T=vt,alpha_TT=a.dd,alpha_TTT=ttt,c=c,half=width,height=height,
                advance=peak,midpoint=middle,separation=peak-middle,direction=direction,
                signal_per_width2=signal,advance_per_width2=delay)


def uniform(row,laws,shape):
    """Bound both time advances divided by u for the whole punctured interval."""
    d = point(row["delta"])
    a,c = -laws["alpha_TT"],laws["c"]
    tm,g = box(row["T_min"]),box(row["g_min"])
    cmin = 1/(8*power(g+UP,3))
    step = (T.hi-T.lo)//100
    demand(T.lo+step*100==T.hi,"third derivative coverage")
    third_boxes = [-third(I(j,j+step),d) for j in range(T.lo,T.hi,step)]
    b = I(min(v.lo for v in third_boxes),max(v.hi for v in third_boxes))
    demand(b.lo>0,"window orientation")
    denom = a+pm(b*I((T-tm).mag())/3)
    demand(denom.lo>0,"Taylor endpoints")
    squared = 2*I(cmin.lo,c.hi)/denom
    middle = b*squared/(6*a)
    # Probe T_m-j*u at j=10 and 25. Bound x/u before evaluating D_xT/u.
    lead = I(10*S,25*S)
    dt = I(lead.hi)*UP
    k = a+pm(b*dt)
    delta = I((cmin-k*lead*lead*UP/2).lo,c.hi)
    ftt = I(max(box(z["Ftt"]).hi for z in shape))
    ft = laws["Ft"]+pm(ftt*dt)
    f = laws["F"]+pm(ft*dt)
    vt = laws["a6_T"]+pm(POWER[2]*dt/power(R,3))
    v = laws["a6"]+pm(I(vt.mag())*dt)
    sx = 2*f+pm(3*I(v.mag())*XB+tail(XB)/XB)
    demand((tm-dt).lo>T.lo and min(k.lo,delta.lo,ft.lo,f.lo,sx.lo)>0,"peak neighborhood")
    ratio = delta/sx
    cap = I((ratio*UP).hi)
    demand(cap.hi<XB.lo,"tightened field")
    coeff = 2*ft+pm(3*I(vt.mag())*cap+tail(cap,1)/cap)
    advance = ratio*coeff/k
    demand(0<middle.lo<=middle.hi<lead.lo<advance.lo<=advance.hi<lead.hi,
           "ordered thermal landmarks")
    peak = ratio*cost(g+I(0,UP.hi))
    delay = (advance-middle)/(4*squared)
    signal = peak/(4*squared)
    demand(delay.lo>3*S//4 and signal.lo>13*S//10 and signal.hi<14*S//10,
           "width normalization")
    return pair(dict(negative_alpha_TTT=b,endpoint_square=squared,midpoint=middle,
                     probes=lead,dt=dt,x_over_step=ratio,curvature=k,DxT_coeff=coeff,
                     advance=advance,separation=advance-middle,peak_density=peak,
                     signal_per_width2=signal,advance_per_width2=delay))


def sample(t,g,d):
    """The stationary solution is already known to be unique in [0,XB]."""
    a,f,ft,v,vt = coefficients(t,d)
    delta = a.v-cost(g)
    demand(delta.lo>0,"not in ordered region")
    def f1(x):
        return -delta+2*f*x+3*v*x*x+pm(tail(x))
    def f2(x):
        return 2*f+6*v*x+pm(tail(x,second=True))
    x = root(I(0,XB.hi),f1,f2)
    dxT = -a.d+2*ft*x+3*vt*x*x+pm(tail(x,1))
    demand(x.lo>0 and x.hi<XB.lo and not f1(x).sign(),"interior displacement")
    return dict(T=t,x=x,photons=cost(g)*x,DxT=dxT)


def peak_value(t,g,d):
    """Stationary x for every temperature in a narrow peak-time bracket."""
    center = mid(t)
    b = t.inv()
    f = quartic_box(center,d,"beta").v-(t-center)*b*b*quartic_box(t,d,"beta").d
    v = sextic_box(t,d)["a6"]
    delta = alpha_range(t,d)-cost(g)
    x = root(I(0,XB.hi),lambda x:-delta+2*f*x+3*v*x*x+pm(tail(x)),
             lambda x:2*f+6*v*x+pm(tail(x,second=True)))
    demand(x.lo>0 and x.hi<XB.lo,"peak signal")
    return cost(g)*x


def profile(row,laws,step):
    d,tm,g0 = [point(row["delta"]),box(row["T_min"]),box(row["g_min"])]
    g = g0+step
    center = fmt(mid(tm).lo)
    low = bracket(d,g,".289",center,-1)
    high = bracket(d,g,center,".294",1)
    half = (high-low)/(2*step.sqrt())
    y = laws["half"]*step.sqrt()/2
    z = [sample(tm+j*y,g,d) for j in (-1,0,1)]
    s = laws["advance"]
    width = step/UP
    before = sample(tm-(s+width)*step,g,d)
    after = sample(tm-(s-width)*step,g,d)
    demand(before["DxT"].hi<0<after["DxT"].lo and (s-width).lo>0 and
           low.hi<before["T"].lo<after["T"].hi<tm.lo<high.lo,"peak bracket")
    normalized = [v["photons"]/(laws["height"]*step) for v in z]
    tp = I(before["T"].lo,after["T"].hi)
    photons = peak_value(tp,g,d)
    middle = (low+high)/2
    demand(tp.hi<middle.lo<=middle.hi<tm.lo and normalized[0].lo>normalized[2].hi,
           "sample orientation")
    square = power(high-low,2)
    return dict(**pair(dict(step=step,g=g,T_entry=low,T_exit=high,half_scaled=half,
                            width_ratio=half/laws["half"],left=normalized[0],
                            middle=normalized[1],right=normalized[2],
                            peak_T=tp,peak_density=photons,T_midpoint=middle,
                            midpoint_advance=(tm-middle)/step,
                            signal_per_width2=photons/square,advance_per_width2=(middle-tp)/square,
                            advance=I((s-width).lo,(s+width).hi))),
                samples=[pair(v) for v in z],early=pair(before),late=pair(after))


def case(row):
    d,g = point(row["delta"]),box(row["g_min"])
    demand(T.lo<box(row["T_min"]).lo<box(row["T_min"]).hi<T.hi and T.lo>box(row["T_plus"]).hi
           and (g+UP).hi<box(row["g_lower"]).lo,"continuous branch")
    ends = [cost(g+UP)-response(I(t),d).v for t in (T.lo,T.hi)]
    demand(min(q.lo for q in ends)>0,"thermal bounds")
    disk = contour(d)
    outer = exterior(row)
    shape = convexity(row,outer)
    laws = asymptotic(row)
    bounds = uniform(row,laws,shape)
    profiles = [profile(row,laws,point(step)) for step in PROBES]
    return dict(delta=row["delta"],T_min=row["T_min"],g_min=row["g_min"],disk=disk,
                end_margins=[z.pair() for z in ends],exterior=outer,shape=shape,
                laws=pair(laws),uniform=bounds,profiles=profiles)


def run(folder):
    path = folder/"window.json"
    data = verified(path)
    demand(data["passed"] and len(data["sections"])==2,"threshold record")
    rows = [case(v) for v in data["sections"]]
    return dict(**provenance((*CODE,"strong_window_fold"),[path]),passed=True,cases=rows,
                T=T.pair(),g_above_min=fmt(UP.lo),cut=fmt(X.lo),optimal_cap=fmt(XB.lo),
                scope="Infinite-chain continuous reentrance only, T>=T_plus. Coherent "
                      "photon density at fixed g. No finite-size or heating-rate assumption.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
