"""Counterpropagating peak locations and signal derivatives in the longitudinal field."""
import argparse
from functools import lru_cache
from pathlib import Path

from ft_tc_crossing_strip_local import (Family, Strip, DOMAIN, D0, H_D, STEP, RAD, CUT,
                                        ONE, ZERO, I, S, fmt, power, point, box, pm,
                                        derivative, compressed, horner, demand)
from ft_tc_crossing_strip_peaks import WINDOWS, MODULES
from ft_tc_global_report import write
from ft_tc_low_peaks import pair
from ft_tc_rectangle import contiguous
from ft_tc_scale_field import provenance
from ft_tc_scale_series import mid, intersect, root
from ft_tc_strong_chart import Local
from ft_tc_upper_join import verified

CODE = (*MODULES,"crossing_strip_shift")


def derivative_factor(nodes,u):
    """The contour stays fixed during differentiation at each real center d."""
    a,b = ONE,ZERO
    for i in nodes:
        b,a = b*(u-i)+a,a*(u-i)
    n = len(nodes)
    distance = RAD-STEP*(1+max(map(abs,nodes)))
    demand(distance.lo>0,"nodes outside contour")
    return (I(b.mag())+I(a.mag())*STEP/RAD)*power(STEP/distance,n)/STEP


class DeltaSlope(Strip):
    """R_d and mixed T,x derivatives. Do not use its arc() to optimize R."""
    def __init__(self,family,d):
        self.d,self.cut,self.order = d,CUT,9
        self.u = u = (d-D0)/STEP
        demand(u.mag()<=S,"strip")
        self.lines = []
        for nodes,poly,err in family.table:
            values = [[v*j/STEP for v in row] for j,row in enumerate(poly) if j]
            if len(values)>3:
                values = [*values[:2],[horner(z,u) for z in zip(*values[2:])]]
            series = []
            for y in values:
                coeff = [y]
                for _ in range(3):
                    coeff.append(derivative(coeff[-1]))
                series.append([compressed(v) for v in coeff])
            error = [e*(len(nodes)-1)/STEP for e in err]
            self.lines.append((list(zip(*series)),error,derivative_factor(nodes,u)))

    @lru_cache(maxsize=512)
    def _at(self,l,h):
        a = super()._at(l,h)
        s = Local(a.t,a.a)
        k = max(0,(2*a.t.inv().hi-12*S)//S)
        s.h = H_D[k]
        s.radius = [r/RAD for r in s.radius]
        return s


def partials(c,w,t):
    row = c.arc(t)
    x,m,p = row["x"],row["M"],row["Mt"]
    r = c.at(t).val
    d = w.at(t).val
    A,B,C = row["Rxx"],row["Rxt"],d(x,1)
    xt,xd = -B/A,-C/A
    xtd = -(d(x,1,1)+r(x,2,1)*xd+d(x,2)*xt+r(x,3)*xt*xd)/A
    md = d(x)
    p2 = r(x,0,2)+B*xt
    pd = d(x,0,1)+B*xd
    p2d = d(x,0,2)+r(x,1,2)*xd+(d(x,1,1)+r(x,2,1)*xd)*xt+B*xtd
    delta = dict(x_d=xd,M_d=md,M_Td=pd,P_d=xd*m+x*md,Q_d=t*(xd*p+x*pd),
                 P_Td=xtd*m+xt*md+xd*p+x*pd,
                 Q_Td=xd*p+x*pd+t*(xtd*p+xt*pd+xd*p2+x*p2d))
    return dict(**row,**delta)


def station(c,w,key,span):
    slope = lambda t:c.arc(t)[key+"t"]
    curvature = lambda t:c.arc(t)[key+"tt"]
    demand(slope(I(span.lo)).lo>0>slope(I(span.hi)).hi,"peak bracket")
    demand(curvature(span).hi<0,"curvature before contraction")
    span = root(span,slope,curvature)
    z = partials(c,w,span)
    demand(z[key+"tt"].hi<0 and not z[key+"t"].sign(),"stationary point")
    dt = -z[key+"_Td"]/z[key+"tt"]
    z.update(dT=dt,dg=-8*power(z["g"],3)*(z["M_d"]+dt*z["Mt"]),
             dPeak=z[key+"_d"])
    return z


def bracket(d,k):
    """A guess only. Its endpoint signs and curvature are always checked."""
    y = 1000*(mid(d)-I(DOMAIN.lo))
    if k=="P":
        guess = point(".125075")+point(".000299")*y+pm(point(".000040"))
    else:
        guess = (point(".145138")-point(".00525")*y-point(".00149")*y*y
                 +pm(point(".00061")))
    return intersect(guess,WINDOWS[k])


def section(family,d):
    c,w = Strip(family,d),DeltaSlope(family,d)
    p,q = [station(c,w,k,bracket(d,k)) for k in ("P","Q")]
    def contrast(a,b,k):
        cross = b[k+"_d"]+b[k+"t"]*b["dT"]
        return (a["dPeak"]*b[k]/a[k]-cross)/a[k]
    drift = dict(T_P=p["dT"],T_Q=q["dT"],g_P=p["dg"],g_Q=q["dg"],
                 peak_P=p["dPeak"],peak_Q=q["dPeak"],dT=q["dT"]-p["dT"],
                 dg=p["dg"]-q["dg"],contrast_P=contrast(p,q,"P"),contrast_Q=contrast(q,p,"Q"))
    demand(all(v.sign()==(1 if k in ("T_P","g_P","g_Q") else -1)
               for k,v in drift.items()),"slope "+str((d.pair(),pair(drift))))
    def keep(row):
        return pair({k:row[k] for k in ("T","g","P","Q","Ptt","Qtt","Pt","Qt",
                                       "P_d","Q_d","P_Td","Q_Td","M_d","Mt")})
    return dict(delta=d.pair(),P=keep(p),Q=keep(q),derivatives=pair(drift))


def envelope(rows):
    names = rows[0]["derivatives"]
    out = {}
    for key in names:
        values = [box(r["derivatives"][key]) for r in rows]
        out[key] = I(min(v.lo for v in values),max(v.hi for v in values))
    return pair(out)


def run(folder):
    f = folder/"peaks.json"
    data = verified(f)
    family = Family(folder)
    demand(data["passed"] and data["delta"]==DOMAIN.pair() and
           all(data["sectors"][k]["T"]==w.pair() for k,w in WINDOWS.items()),"peak ranges")
    src = provenance(CODE,[f,*family.files])
    grid = [DOMAIN.lo+(DOMAIN.hi-DOMAIN.lo)*i//40 for i in range(41)]
    rows = []
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        rows.append(section(family,I(a,b)))
        if i%5==4:
            print(i+1,flush=True)
    contiguous(rows,"delta",DOMAIN.lo,DOMAIN.hi)
    demand(src["hashes"]==provenance(CODE,[f,*family.files])["hashes"],"source drift")
    return dict(**src,passed=True,delta=DOMAIN.pair(),derivatives=envelope(rows),cells=rows,
                scope="Partial T derivatives locate stationary points. Total d/dDelta "
                      "derivatives include motion of the peak and of the onset coupling.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
