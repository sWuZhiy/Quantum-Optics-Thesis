"""Envelope the full cold arcs from longer spatial traces, orders 18 and 20."""
import argparse
from fractions import Fraction as F
from math import comb, factorial
import json
from pathlib import Path

from ft_tc_deep_chart import Deep, certificates, DOMAIN, CENTER, WIDTH, N, HC
from ft_tc_deep_peaks import analyze, SOURCES, LOWER
from ft_tc_deep_trace import BASE, DEPTH, JOBS
from ft_tc_enclosure import I, S, ONE, ZERO, fmt
from ft_tc_global_report import sha, write
from ft_tc_low_surface import Section
from ft_tc_open_trace import demand
from ft_tc_rectangle import derivative
from ft_tc_scale_coeff import _known
from ft_tc_scale_field import point, power, box, pm, dot, weights, roots, provenance
from ft_tc_scale_series import inside, width
from ft_tc_upper_bounds import tail, enclose
from ft_tc_upper_join import verified

LABELS = ("0.40005","0.4001")
CODE = (*SOURCES,"deep_trace","deep_series")


def load_table(path,label,n,order):
    obj = verified(path)
    demand((label,n) in JOBS and obj["order"]==JOBS[label,n]>=order
           and (obj["base"],obj["n"],obj["delta"],obj["degree"],obj["scale_digits"])
           ==(BASE,n,label,DEPTH,60),"ring identity")
    rows = [[I(*p) for p in row[:order+1]] for row in obj["values"]]
    demand(len(rows)==DEPTH+1 and all(len(r)==order+1 for r in rows),"moment dimension")
    demand(rows[0][0].lo==rows[0][0].hi==S*2**n and rows[1][0].sign()==0,"free spins")
    demand(rows[2][1].lo==rows[2][1].hi==S*n*2**(n-2),"two flips")
    d = point(label)
    demand(not (rows[2][0]-n*(point(".04")+d*d/4)*2**n).sign(),"classical trace")
    demand(all(v.hi-v.lo<=1 for row in rows for v in row),"outward rounding")
    # Optional execution record when run by the task scheduler.
    status = path.with_name("status.json")
    if status.exists():
        rec = json.loads(status.read_bytes())
        demand((rec["phase"],rec["exit"],rec["n"],rec["delta"],rec["hash"],rec["sha256"])
               ==("complete",0,n,label,sha(path),obj["hashes"]["code/src/ft_tc_deep_trace.py"]),
               "worker provenance")
    return rows


def spectrum(beta,d,tables,order):
    a,b = [(beta*(point(".2")+q*d/2)).exp() for q in (1,-1)]
    gap = ((a-b)*(a-b)+4*(-2*beta/5).exp()).sqrt()
    lam = (a+b+gap)/2
    rho = (a+b-gap)/(2*lam)
    demand(0<rho.lo<=rho.hi<S and 9*beta.hi<=100*S,"domain")
    y = {}
    for n,table in tables.items():
        line = table[-1]
        for k in range(DEPTH,0,-1):
            line = [v+beta*w/k for v,w in zip(table[k-1],line,strict=True)]
        norm = power(lam,n)
        y[n] = [(u+I(-1,1))/norm for u in line]
        demand(not (y[n][0]-1-power(rho,n)).sign(), "classical partition")
    p,q,log = [ONE],[rho],[ZERO]
    for k in range(1,order+1):
        l,u = [(y[n][k]-_known(p,n)-_known(q,n))/n for n in (order+1,order+2)]
        p.append((u-rho*l)/(1-rho))
        q.append((l-u)/(power(rho,order)*(1-rho)))
        log.append(p[k]-sum((i*log[i]*p[k-i] for i in range(1,k)),ZERO)/k)
    return [-v/beta for v in log[1:]]


def interpolate(d,tables,order):
    nodes = roots(N)
    basis = list(zip(*(weights(z) for z in nodes)))
    samples = [spectrum(CENTER+WIDTH*z,d,tables,order) for z in nodes]
    return [[(dot(a,b)*(1 if i==0 else 2)/N).pair()
             for i,a in enumerate(basis)] for b in zip(*samples)]


def rem(order,x,j):
    r,u = HC*HC,I(x.hi)
    demand(0<=x.lo<=x.hi<r.lo and 0<=j<=3,"domain")
    return sum((comb(j,i)*(factorial(order)//factorial(order-i))*factorial(j-i)
                *power(u,order-i)/power(r-u,1+j-i) for i in range(j+1)),ZERO)/power(r,order)


class LongSection(Section):
    def val(self,x,j=0,r=0):
        demand(0<=r<=3 and 0<=j<=3,"derivative")
        k = len(self.a)
        y = ZERO
        for i in range(k-1,j-1,-1):
            y = x*y-self.a[i][r]*(factorial(i)//factorial(i-j))
        return y+pm(self.radius[r]*rem(k,x,j))

    def gain(self,x):
        v = ZERO
        for a in reversed(self.a[1:]):
            v = x*v-a[0]
        return x*v+pm(self.radius[0]*rem(len(self.a),x,0))


class Long(Deep):
    def __init__(self,data):
        self.cut = point(data["cut"])
        self.label = data["delta"]
        self.d = point(self.label)
        self.order = len(data["curves"])
        demand(self.label in LABELS and self.order in (9,10),"domain")
        # Same contours for both fixed fields. All coefficients are recomputed.
        certificates()
        self.err,self.poly = [],[]
        for k,line in enumerate(data["curves"],1):
            demand(len(line)==N,"shape")
            m = F(".512")/(F("6.6")*F(".15")**(2*k))
            self.err.append([enclose(tail(N,F(2),m,j)*F(63,125)**j) for j in range(4)])
            coeff = [[box(y) for y in line]]
            for _ in range(3):
                coeff.append(derivative(coeff[-1]))
            self.poly.append(coeff)

    def at(self,t):
        return LongSection(t,self._at(t.lo,t.hi).a)


def compare_coefficients(c,original):
    # Same inverse-temperature knots for .40005, different ones for .4001.
    if c.label==LABELS[0]:
        row = original["rows"][0]
        for polys,line in zip(c.poly[:original["order"]],row["curves"],strict=True):
            demand(all(not (v-box(y)).sign() for v,y in zip(polys[0],line,strict=True)),"modes")
        return dict(all_modes=N*original["order"])
    from ft_tc_low_refine import Refined
    prev = Refined(original,c.label,c.cut)
    temps = (".1",".10255",".114",".12555214",".13042090",".136",".14")
    for t in temps:
        old,new = prev.at(point(t)),c.at(point(t))
        for i in range(7):
            demand(all(not (a-b).sign() for a,b in zip(old.a[i],new.a[i],strict=True)),"derivatives")
    return dict(off_grid=temps,orders=7,derivatives=[0,1,2,3])


def run(folder,order):
    demand(order in (9,10) and DEPTH==330 and 2**93*58**331*S<factorial(331),"trace")
    files,curves,cases,comparisons = [],[],[],[]
    for label in LABELS[:2 if order==9 else 1]:
        paths = [folder/"worker"/f"{label[2:]}-{n}"/"trace.json" for n in (order+1,order+2)]
        tables = {n:load_table(p,label,n,order) for n,p in zip((order+1,order+2),paths)}
        files.extend(paths)
        files.extend(p.with_name("status.json") for p in paths if p.with_name("status.json").exists())
        if label==LABELS[0]:
            ins = [folder/"window.json",folder/("peaks.json" if order==9 else "series9.json"),
                   folder/("moments.json" if order==9 else "series9.json")]
            windows,old,fine = map(verified,ins)
        else:
            ins = [LOWER/f for f in ("window.json","refined.json","moments.json","chart.json")]
            windows,old,prev,base = map(verified,ins)
            fine = dict(base=base,fine=prev)
        files.extend(ins)
        w, = [s for s in windows["sections"] if s["delta"]==label]
        prev, = [s for s in old["cases"] if s["delta"]==label]
        demand(windows["passed"] and old["passed"],"previous inputs")
        row = dict(delta=label,cut=w["cut"],curves=interpolate(point(label),tables,order))
        chart = Long(row)
        audit = compare_coefficients(chart,fine)
        z = analyze(chart,w)
        for key in ("P","Q"):
            for j in ("T","g","P","Q","x","phi","height","one_percent_T"):
                demand(inside(box(z[key][j]),box(prev[key][j])),f"inclusion {key}/{j}")
        a,b = [box(y["metrics"]["dg"]) for y in (prev,z)]
        demand(inside(b,a) and width(a)>50*width(b),"width reduction")
        print(label,order,width(a)//width(b),b.pair(),flush=True)
        comparisons.append(dict(delta=label,width_gain=width(a)//width(b),**audit))
        curves.append(row)
        cases.append(z)
    return dict(**provenance(CODE,files),passed=True,order=order,degree=DEPTH,rows=curves,
                cases=cases,comparisons=comparisons,domain=DOMAIN.pair())


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--order",type=int,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve(),args.order))
