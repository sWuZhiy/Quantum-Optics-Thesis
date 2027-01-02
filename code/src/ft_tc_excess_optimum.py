"""Check thermal markers along the first-order arc using narrower complex domains."""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_excess_near import (Anchored, Surface, Slope, CODE, BAND, SOURCE, ROOT,
    I, S, scaled, fmt, point, box, pm, power, demand, mid, root, pair, provenance, write,
    verified, station, at_joint, S_delta, isolate, arclocations)
from ft_tc_strong_chart import Local
from ft_tc_scale_series import intersect

BASE = ROOT/"results/runs/2027-01-02-ft-tc-excess"
NAMES = (*CODE,"excess_optimum")
ORIGIN = point("6.6")
WIDTH = point(".1")
R = point(".14")
RADII = [point(v) for v in ([".50"]*3+[".49"]*4+[".48"]*5+[".47"]*4)]
FOCUS = box([".39799",".398"])


@lru_cache(None)
def contours():
    return [isolate(ORIGIN+i*WIDTH-R,ORIGIN+(i+1)*WIDTH+R,h,I(BAND.lo))
            for i,h in enumerate(RADII)]


class Narrow(Surface):
    """Use a smaller complex beta disk for a larger h disk, only for the missing tail."""
    def at(self,t):
        v = super().at(t)
        b = t.inv()
        if b.lo<ORIGIN.lo or b.hi>(ORIGIN+len(RADII)*WIDTH).hi:
            return v
        contours()
        i = min(len(RADII)-1,(b.hi-ORIGIN.lo)//WIDTH.lo)
        s = Local(t,v.a)
        s.h = RADII[i]
        s.radius = [2*a for a in (t,1+b/R,2*power(b,3)/power(R,2),
                                    6*power(b,5)/power(R,3)+6*power(b,4)/power(R,2))]
        return s


def peaks(family,d):
    c,w = Narrow(family,d),Slope(family,d)
    p = station(c,w,"P",box([".1246",".12515"]))
    # Stay close to the approximate root for the heat peak. Sign tests at both ends
    # and the concavity proof from mid.json control the result.
    v = I(BAND.hi)-d
    center = point(".14752")+v*(point("4.3")-v*700)
    q = station(c,w,"Q",center+pm(point(".00023")))
    j = at_joint(c,w,I(p["T"].hi,q["T"].lo),q["Q"]/p["P"])
    return c,dict(P_at_Q=q["P"],T_P=p["T"],T_Q=q["T"],P_max=p["P"],Q_max=q["Q"],
                  T_j=j["T"],g_j=j["g"],P_j=j["P"],Q_j=j["Q"],
                  ratio=intersect(j["P"]/p["P"],j["Q"]/q["Q"]))


def protocol(c,z,p0):
    """Locate P=P0 and the equal thermal fraction on the same coexistence arc."""
    m,q = z["P_max"],z["Q_max"]
    k = m-p0
    demand(k.lo>0 and (p0-z["P_at_Q"]).lo>0,"platform bracket")
    detail = dict(P0=p0,thermal_peak=k,excess=z["P_j"]-p0,
                  fraction=(z["P_j"]-p0)/k)
    for name,rate in (("plateau",I(0)),("thermal",k/q)):
        def gap(t):
            y = c.arc(t)
            return y["P"]-p0-rate*y["Q"]
        def slope(t):
            y = c.arc(t)
            return y["Pt"]-rate*y["Qt"]
        span = I(z["T_P"].hi,z["T_Q"].lo)
        demand(gap(I(span.lo)).lo>0>gap(I(span.hi)).hi,"bracket")
        for _ in range(7):
            a = mid(span)
            side = gap(a).sign()
            if not side:
                break
            span = I(a.lo,span.hi) if side>0 else I(span.lo,a.hi)
        t = root(span,gap,slope)
        arc = c.arc(t)
        demand(arc["Pt"].hi<0<arc["Qt"].lo,"inner orientation")
        detail["T_"+name],detail["g_"+name] = t,arc["g"]
        if name=="plateau":
            detail["weight"] = arc["Q"]*m/(q*p0)
        else:
            detail["retained"] = intersect(arc["Q"]/q,(arc["P"]-p0)/k)
    demand(detail["T_thermal"].hi<z["T_j"].lo,"temperature order")
    return detail


def locations(family,zero):
    rows = []
    for label in (".397993",".397992",".39799",".398",".3975",".39775"):
        d = point(label)
        p0, = [box(r["P0"]) for r in zero["rows"] if r["delta"]==d.pair()]
        c,z = peaks(family,d)
        y = protocol(c,z,p0)
        side = 1 if d.lo>=scaled(".397993") else -1
        demand(y["excess"].sign()==(y["weight"]-1).sign()==side,"two tests")
        old = arclocations(family,d)
        for k in set(z)&set(old):
            intersect(z[k],old[k])
        ratio = (old["P_j"].hi-old["P_j"].lo)//(z["P_j"].hi-z["P_j"].lo)
        rows.append(dict(delta=fmt(d.lo),**pair(z),**pair(y),P_j_gain=ratio))
        print(label,rows[-1]["excess"],flush=True)
    return rows


def run():
    family = Anchored()
    files = [BASE/(a+".json") for a in ("near/mid","near/cold","outer/far","outer/hot","zero/zero")]
    m,c,f,h,z = map(verified,files)
    demand(all(v["passed"] and v["delta"]==BAND.pair() for v in (m,c,f,h))
           and z["passed"] and z["band"]["delta"]==BAND.pair(),"strip")
    demand(box(f["T"]).pair()==m["T"]==["0.06","0.166"] and c["T"]==["0","0.06"]
           and m["max_x"]==f["x_min"]=="0.016","match")
    info = provenance(NAMES,[*family.files,*files])
    rows = locations(family,z)
    demand(info==provenance(NAMES,[*family.files,*files]),"reproducibility")
    return dict(**info,passed=True,delta=BAND.pair(),rows=rows,disks=contours(),
                scope="Infinite-chain global peaks and coexistence readouts at the listed fields.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    write(parser.parse_args().output,run())
