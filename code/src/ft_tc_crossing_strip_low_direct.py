"""Independent direct ninth coefficient at d=.398 from 10,11-site traces."""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from ft_tc_crossing_strip_low_trace import LABEL, ORDER, DEN, hashes, MODULES
from ft_tc_crossing_strip_low_peaks import TURN, audit, real_disks
from ft_tc_crossing_strip_low_local import CUT
from ft_tc_crossing_strip_joint import (MODULES as SOURCES, at_joint, Family, LowSlope, LOW,
    station, low, I, S, box, point, pair, demand, root, provenance, write, verified)
from ft_tc_global_report import sha
from ft_tc_strong_chart import Strong, derivative
from ft_tc_strong_moments import (DEPTH, CODE, CENTER, WIDTH, roots, weights, N, dot,
                                  spectrum)
from ft_tc_upper_bounds import enclose, tail

ALL = tuple(dict.fromkeys((*MODULES,*SOURCES,*CODE,"crossing_strip_low_direct")))


def load(status,raw):
    rec,data = map(verified,(status,raw))
    demand(rec["sha256"]==sha(raw) and rec["complete"]==2 and rec["phase"]=="complete"
           and not rec["exit"] and rec["hashes"]==data["hashes"]==hashes(),"worker")
    demand(data["passed"] and data["delta"]==LABEL=="0.398" and data["degree"]==DEPTH==450
           and data["order"]==ORDER==9 and data["den"]==DEN==1000 and data["scale"]==S
           and 2**113*100**451*S<factorial(451) and N==128,"order")
    tables = {}
    d = point(LABEL)
    for j,r in zip((10,11),data["rings"],strict=True):
        a = [[I(*p) for p in row] for row in r["values"]]
        demand(len(a)==DEPTH+1 and j==r["n"] and all(len(z)==ORDER+1 for z in a)
               and all(0<=v.hi-v.lo<=1 for z in a for v in z),"dimensions")
        demand(a[0][0].lo==a[0][0].hi==S*2**j and not a[1][0].mag() and
               a[2][1].lo==a[2][1].hi==S*j*2**(j-2) and
               not (a[2][0]-j*(point(".04")+d*d/4)*2**j).sign(),"classical powers")
        tables[j] = a
    return tables


def moments(tables,old):
    z = roots(N)
    b = list(zip(*(weights(y) for y in z)))
    items = [spectrum(CENTER+WIDTH*w,point(LABEL),tables,ORDER) for w in z]
    curves = [[dot(a,line)*(1 if i==0 else 2)/N
               for i,a in enumerate(b)] for line in zip(*items)]
    row, = [r for r in old["rows"] if r["delta"]==LABEL]
    demand(old["order"]==5 and old["N"]==N and len(row["curves"])==5,"earlier nodes")
    for x,y in zip(curves[:5],row["curves"],strict=True):
        demand(all(not (a-box(v)).sign() for a,v in zip(x,y,strict=True)),"low moments")
    return curves


class Direct(Strong):
    def __init__(self,curves):
        self.d,self.cut,self.order = point(LABEL),CUT,ORDER
        self.poly,self.err = [],[]
        for k,line in enumerate(curves,1):
            coeff = [line]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            self.poly.append(coeff)
            m = F(2)/(F("4.625")*F(".065")**(2*k))
            self.err.append([enclose(tail(N,F(2),m,j)*F(2,11)**j) for j in range(4)])


def peaks(c,w):
    p,q = [station(c,w,k,low(c.d,k)) for k in ("P","Q")]
    s = q["Q"]/p["P"]
    j = at_joint(c,w,I(p["T"].hi,q["T"].lo),s)
    f = lambda t:c.at(t).a[1]
    demand(f(I(TURN.lo))[0].hi<0<f(I(TURN.hi))[0].lo,"root")
    t = root(TURN,lambda v:f(v)[0],lambda v:f(v)[1])
    g = 1/(4*c.at(t).val(I(0)).sqrt())
    tt,tg = (q["T"]-p["T"])/(t-p["T"]),(p["g"]-q["g"])/(p["g"]-g)
    values = dict(T_P=p["T"],T_Q=q["T"],g_P=p["g"],g_Q=q["g"],T_star=t,g_star=g,
        peak_P=p["P"],peak_Q=q["Q"],dT=q["T"]-p["T"],dg=p["g"]-q["g"],
        contrast_P=1-q["P"]/p["P"],contrast_Q=1-p["Q"]/q["Q"],
        T_QS=t-q["T"],g_QS=q["g"]-g,theta_T=tt,theta_g=tg)
    h,b = j["P"]/p["P"],j["Q"]/q["Q"]
    demand(not (h-b).sign(),"balanced")
    joint = dict(T=j["T"],g=j["g"],P=j["P"],Q=j["Q"],relative=h,
        eta_T=(j["T"]-p["T"])/values["dT"],eta_g=(p["g"]-j["g"])/values["dg"])
    demand(min(k.lo for k in (*values.values(),*joint.values()))>0 and
           2*joint["eta_g"].lo>S and 2*joint["eta_T"].lo>S,"orientation")
    return values,joint


def run(folder):
    family = Family(folder)
    files = [folder/"trace"/(n+".json") for n in ("status","trace")]+[
        folder/(n+".json") for n in ("low-peaks","low-shift")]+family.files
    src = provenance(ALL,files)
    a,b = map(verified,files[2:4])
    demand(a["passed"] and b["passed"] and a["delta"]==b["delta"]==LOW.pair()
           and a["disks"]==real_disks(),"prior")
    curves = moments(load(*files[:2]),verified(files[4]))
    c = Direct(curves)
    y,j = peaks(c,LowSlope(family,c.d))
    old = b["endpoints"][0]["values"]
    shrink = {}
    for k,z in y.items():
        p = box(old[k])
        demand(not (z-p).sign(),"endpoint mismatch "+k)
        shrink[k] = (p.hi-p.lo)//max(1,z.hi-z.lo)
    demand(min(shrink[k] for k in ("T_P","T_Q","g_P","g_Q"))>1,"no improvement")
    demand(src["hashes"]==provenance(ALL,files)["hashes"],"source drift")
    return dict(**src,passed=True,delta=LABEL,N=N,degree=DEPTH,order=ORDER,
                overlap_modes=5*N,curves=[[v.pair() for v in row] for row in curves],
                shrink=shrink,values=pair(y),joint=pair(j),
                scope="Direct trace coefficients at d=.398. Same spatial path method, "
                      "independent of longitudinal interpolation for peak locations.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
