"""Certified one-sided errors for finite-ring quantum quadrature readout.

Quantities in this file are outward intervals.  See finite-t-strong-size.md
for the centroid inequality and the comparison with a boundary tilt.
"""
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_open_trace import demand
from ft_tc_scale_field import box, point, pm, power

RING = ONE+point("1e-20")
PI_ROOT = box(["1.7724", "1.7725"])
SPLIT = point(".60")


def lo(x):
    return I(x.lo)


def hi(x):
    return I(x.hi)


def decay(t):
    """An upper bound even when t is beyond the direct exp range."""
    demand(t.lo >= 0, "decay exponent")
    return hi((-I(min(t.lo, 32*S))).exp())


def qtail(z):
    """Upper bound on integral_z^infty exp(-v^2) dv for z>=0."""
    demand(z.lo >= 0, "Gaussian tail")
    return hi(decay(z*z)/(z+(z*z+point("1.27")).sqrt()))


def quantum(t):
    """Ratio of the path upper constant to the centroid lower constant."""
    demand(t.lo >= point(".09").hi and t.hi <= S//4, "temperature")
    # exp(.4/.09)<100 and .99^100<1/2. The old ring estimate
    # then still gives r_N-1 < 1e-20 for N>=10^6.
    demand((point(".4")/point(".09")).exp().hi < 100*S and
           2*99**100 < 100**100 and 100*10**20 < 2**9999, "ring bound")
    h = ONE/(2*lo(t))
    return hi(RING*lo(t)*(h.exp()-(-h).exp()))


def parameters(bounds, temperature, error):
    """Read a coexistence box, including the full local temperature band."""
    t,g,x,p,cut,c,rt,cap,gap,tail = (box(bounds[k]) for k in
        ("t","g","x","p","cut","c","rt","cap","gap","tail_t"))
    drift = hi(error)+I((temperature-t).mag())
    actual = temperature+pm(error)
    demand(temperature.lo==temperature.hi and error.lo>=0 and drift.hi<=cap.lo
           and min(g.lo,p.lo,x.lo,c.lo,gap.lo)>0 and x.hi<cut.lo
           and min(rt.lo,tail.lo)>=0 and not (p-x/(16*g*g)).sign(),
           "field and temperature coverage")
    unit = lo(c)*x*x
    return dict(g=g,x=x,p=p,t=actual,unit=unit,chi=hi(hi(c)/lo(c)),
                rate=lo(unit*x/(2*actual)),U=lo(cut/x),G=quantum(actual),
                thermal=hi(drift*rt),gap=lo(gap-drift*tail),drift=drift)


def tilt(v,distance,below):
    """Compare to g0 +/- distance, preserving the common unknown g0."""
    g = v["g"]
    h = g-distance if below else g+distance
    demand(distance.lo>0 and h.lo>0, "tilt direction")
    diff = distance*(g+h)/(16*g*g*h*h)
    e = lo(2*(diff-v["thermal"])/v["unit"])
    E = hi(2*(diff+v["thermal"])/v["unit"])
    f = lo(2*(v["gap"]+(diff if below else -diff))/v["unit"])
    chi = v["chi"]

    def root(q):
        # Invert (z-1)(3z-1)=q for z>=1.
        return ONE+q/(1+(ONE+3*q).sqrt())

    if e.lo<=0 or E.hi>point(".14").lo:
        return None
    z = I(root(e/chi).lo,root(E).hi) if not below else ZERO
    if z.hi>=v["U"].lo:
        return None
    return e,E,f,z


def normal_tail(a,edge,e,f,U):
    """Upper integral of u>=edge, times sqrt(a), positive half-axis."""
    demand(0<edge.lo<=edge.hi<SPLIT.lo and f.lo>0, "normal tail")
    # Each local segment is bounded with a separate Gaussian majorant.
    segments = [point(z) for z in (".01",".05",".15",".30",".45")]+[SPLIT]
    low = edge
    near = ZERO
    for high in segments:
        if high.lo>low.hi:
            k = 1-high
            near += qtail((a*low).sqrt()*k)/k
            low = high
    # Use one quarter of u(u-1)^2 to complete the square in e(u-1).
    loss = e-e*e/SPLIT
    side = decay(a*loss)*PI_ROOT/(2*SPLIT*point(".75").sqrt())
    far = qtail((a*f*U).sqrt())/f.sqrt()
    return hi(near+side+far)


def ordered_tail(a,edge,e,E,f,z,U,right):
    """Upper integral in one direction from the shifted ordered saddle."""
    if right:
        demand(edge.lo>z.hi and f.lo>0, "ordered right tail")
        side = qtail((a*edge).sqrt()*(edge-hi(z)))/(2*edge)
        far = decay(a*e)*qtail((a*f*U).sqrt())/f.sqrt()
        return hi(side+far)
    demand(0<edge.lo<=edge.hi<z.lo, "ordered left tail")
    # Subtract the true minimum, which never exceeds -e.
    central = decay(a*e)*PI_ROOT/(2*((1-SPLIT)*(1-SPLIT)-E).sqrt())
    low = SPLIT
    side = ZERO
    for end in (".75",".84",".9",".94",".96",".98","1"):
        high = I(min(point(end).hi,edge.hi))
        if high.lo>low.hi:
            side += qtail((a*low).sqrt()*(lo(z)-high))/(2*low)
            low = high
    if edge.hi>low.hi:
        side += qtail((a*low).sqrt()*(lo(z)-edge))/(2*low)
    return hi(central+side)


def good_mass(a,edge,chi,E,z,U,right):
    """Lower integral in the complementary half-space, times sqrt(a)."""
    if z.hi==0:
        r = (chi+E).sqrt()
        return lo((PI_ROOT/2-qtail((a*edge).sqrt()*r))/r)
    # An inset of L/sqrt(A) on both sides, clipped on the event side.
    d = edge-hi(z) if right else lo(z)-edge
    L = I(min(2*S,((U-hi(z))*a.sqrt()).lo,(lo(z)*a.sqrt()).lo))
    m = I(min(L.lo,(a.sqrt()*d).lo))
    demand(m.lo>0, "good inset")
    upper = hi(z)+L/a.sqrt()
    r = (chi*upper+E).sqrt()
    return lo((PI_ROOT-qtail(L*r)-qtail(m*r))/(2*upper.sqrt()*r))


def certify_tail(v,n,distance,threshold,controls,kind,center=False):
    """threshold is |v| at the event boundary before the path safety margin.

    kind: normal means a high read on the low-g side, left/right denote
    a low/high reading on the high-g side.  controls only sets smearing.
    """
    demand(n>=10**6 and kind in ("normal","left","right"), "event")
    below = kind=="normal"
    right = kind=="right"
    w = tilt(v,distance,below)
    if w is None:
        return None
    e,E,f,z = w
    a = n*v["rate"]
    exponent = 32 if center else 11
    blur = hi((exponent*ONE/(4*n*v["t"]*v["p"])).sqrt()*controls/v["g"])
    leak = 2*decay(exponent*ONE)
    if threshold.lo<=blur.hi or (kind!="left" and f.lo<=0):
        return None
    edge = (hi(threshold)+blur if kind=="left" else lo(threshold)-blur)
    edge = hi(edge*edge) if kind=="left" else lo(edge*edge)
    if ((below and edge.hi>=SPLIT.lo) or (right and edge.lo<=z.hi)
            or (kind=="left" and edge.hi>=z.lo)):
        return None
    if below:
        bad = normal_tail(a,edge,e,f,v["U"])
    else:
        bad = ordered_tail(a,edge,e,E,f,z,v["U"],right)
    good = good_mass(a,edge,v["chi"],E,z,v["U"],right)
    if good.lo<=0:
        return None
    odds = hi(v["G"]*((ONE+leak)*bad/good+leak)/(ONE-leak))
    miss = hi(odds/(ONE+odds))
    return dict(miss=fmt(miss.hi),a=fmt(a.lo),tilt=[fmt(e.lo),fmt(E.hi)],
                z=z.pair(),far=fmt(f.lo),edge=fmt(edge.lo),blur=fmt(blur.hi),
                bad=fmt(bad.hi),good=fmt(good.lo))
