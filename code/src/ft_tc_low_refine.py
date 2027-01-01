"""Re-enclose the two maxima and compare h^14 with h^12 on each arc."""
import argparse
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

from ft_tc_enclosure import I, ZERO, fmt
from ft_tc_global_report import write
from ft_tc_low_moments import ORDER, DEPTH
from ft_tc_low_peaks import MODULES, check, cover, peak, pair
from ft_tc_low_surface import Chart, Section, N, HC, tail, enclose
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative
from ft_tc_scale_field import box, power, pm, provenance
from ft_tc_scale_series import width, inside
from ft_tc_upper_join import verified


def remainder(x,j):
    """Absolute bound on the jth derivative of sum_{k>=7} x^k/r^(k+1)."""
    r = HC*HC
    u = I(x.hi)
    demand(0<=j<=3 and 0<=x.lo<=x.hi<r.lo, "series domain")
    terms = (comb(j,i)*(factorial(ORDER)//factorial(ORDER-i))*factorial(j-i)
             *power(u,ORDER-i)/power(r-u,1+j-i) for i in range(j+1))
    return sum(terms,ZERO)/power(r,ORDER)


class Extended(Section):
    def _evaluate(self,x,j,r,skip):
        demand(0<=r<=3 and 0<=j<=3,"partial derivative")
        y = ZERO
        for i in range(ORDER-1,max(j,skip)-1,-1):
            y = x*y-self.a[i][r]*(factorial(i)//factorial(i-j))
        if skip:
            y = x*y
        return y+pm(self.radius[r]*remainder(x,j))

    def val(self,x,j=0,r=0):
        return self._evaluate(x,j,r,0)

    def gain(self,x):
        return self._evaluate(x,0,0,1)


class Refined(Chart):
    def __init__(self,data,label,cut):
        base = data["base"]
        fine = data["fine"]
        super().__init__(base,label,cut)
        demand(fine["order"]==ORDER and fine["N"]==N and fine["degree"]==DEPTH,"basis")
        row, = [z for z in fine["rows"] if z["delta"]==self.label]
        demand(len(row["curves"])==ORDER==7,"terms")
        for i,line in enumerate(row["curves"]):
            coeff = [[box(v) for v in line]]
            demand(len(line)==N,"order")
            if i<6:
                demand(all(not (a-b).sign() for a,b in zip(coeff[0],self.poly[i][0],strict=True)),
                       "inconsistent moment pairs")
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            if i<6:
                self.poly[i] = coeff
            else:
                self.poly.append(coeff)
        m = F(".512")/(F("6.75")*F(".17")**(2*ORDER))
        extra = [enclose(tail(N,F(2),m,r)*F(7,10)**r) for r in range(4)]
        self.err = [*self.err,extra]

    def at(self,t):
        return Extended(t,self._at(t.lo,t.hi).a)


def run(folder):
    files = [folder/(s+".json") for s in ("chart","moments","window","peaks")]
    base,fine,win,old = map(verified,files)
    demand(win["passed"] and old["passed"] and len(win["sections"])==2,"source")
    cases = []
    for w,prev in zip(win["sections"],old["cases"],strict=True):
        c = Refined(dict(base=base,fine=fine),w["delta"],box([w["cut"]]*2))
        probes = check(c)
        rows = cover(c,w)
        p,q = (peak(c,key,rows) for key in ("P","Q"))
        dg = p["g"]-q["g"]
        metrics = dict(dg=dg,dT=q["T"]-p["T"],g_ppm=dg*1000000/p["g"],
                       abs_dP=p["P"]-q["P"],abs_dQ=q["Q"]-p["Q"],
                       P_contrast=1-q["P"]/p["P"],Q_contrast=1-p["Q"]/q["Q"])
        new = dict(delta=c.label,cut=w["cut"],P=pair(p),Q=pair(q),
                   metrics=pair(metrics),checks=probes,cells=rows)
        demand(all(inside(value,box(prev["metrics"][k])) for k,value in metrics.items()),
               "metrics inclusion")
        demand(new["delta"]==prev["delta"],"match")
        for tag in ("P","Q"):
            for k in ("T","g","x","phi","P","Q","height","one_percent_T"):
                demand(inside(box(new[tag][k]),box(prev[tag][k])),"inclusion "+tag+" "+k)
        factor = width(box(prev["metrics"]["dg"]))//width(box(new["metrics"]["dg"]))
        demand(factor>50,"sharpening")
        new["width_gain"] = factor
        new["extra_budget"] = [fmt(q.hi) for q in c.err[-1]]
        cases.append(new)
    return dict(**provenance((*MODULES,"low_refine","low_moments"),files),cases=cases,
                compared_modes=6*N*len(cases),passed=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    opt = parser.parse_args()
    if opt.output.exists():
        raise FileExistsError(opt.output)
    result = run(opt.input.resolve())
    for row in result["cases"]:
        print(row["delta"],row["metrics"]["dg"],row["width_gain"])
    write(opt.output,result)
