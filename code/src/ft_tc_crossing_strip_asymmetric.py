"""Verify all (not just equal) relative-retention cuts on the coexistence arc."""
import argparse
import json
import os
from pathlib import Path
import platform

from ft_tc_crossing_strip_joint import (MODULES, STAGES, Family, LOW, FoldStrip,
    FoldSlope, Signed, surface, peak, station, ZERO, I, S, point, box, fmt,
    pair, partials, entropy, demand, contiguous, verified)
from ft_tc_crossing_strip_hot import BASE, now, digest
from ft_tc_crossing_strip_local import BASE as STRONG
from ft_tc_crossing_strip_fold_loss import pieces, shape
from ft_tc_crossing_strip_joint_tip import hull
from ft_tc_global_report import ROOT

SOURCES = (*MODULES,"crossing_strip_asymmetric","crossing_strip_hot")
TIP = box([".4002585147",".400258515"])
# Initial subdivisions in d, then in normalized temperature.
GRID = ((20,112),(40,96),(25,76),(20,44),(24,32))


def hashes(folder):
    paths = [Path(__file__).resolve().with_name("ft_tc_"+k+".py") for k in SOURCES]
    for path in (folder/"nodes.json",folder/"center.json",STRONG/"moments9.json"):
        paths.append(path)
        paths.extend(ROOT/k for k in verified(path)["hashes"])
    return {p.relative_to(ROOT).as_posix():digest(p) for p in paths}


def rates(c,w,z):
    """m=P_Td, K=-P_TT, Z=S_d/S, r=S_T/S. S=Q/P, suffix 1 denotes d/dT."""
    r,d = [f.at(z["T"]).val for f in (Signed(c),w)]
    x,h = z["x"], z["x_d"]
    t = -z["Rxt"]/z["Rxx"]
    tt = -(r(x,1,2)+2*r(x,2,1)*t+r(x,3)*t*t)/z["Rxx"]
    a,b = z["M"],z["Mt"]
    y = r(x,0,2)+z["Rxt"]*t
    third = r(x,0,3)+3*r(x,1,2)*t+3*r(x,2,1)*t*t+r(x,3)*t*t*t
    z = dict(z,xt=t,xtt=tt,Mtt=y,Mttt=third)
    e,f = z["M_d"],z["M_Td"]
    C = r(x,2)
    td = -(d(x,1,1)+r(x,2,1)*h+d(x,2)*t+r(x,3)*t*h)/C
    ttd = -(d(x,1,2)+r(x,2,2)*h+2*(d(x,2,1)+r(x,3,1)*h)*t
            +2*(r(x,2,1)+r(x,3)*t)*td+(d(x,3)+r(x,4)*h)*t*t
            +(d(x,2)+r(x,3)*h)*tt)/C
    g = d(x,0,2)+2*d(x,1,1)*t+d(x,2)*t*t+d(x,1)*tt
    mt = ttd*a+tt*e+2*td*b+2*t*f+h*y+x*g
    zt = g/b-f*y/(b*b)-f/a+e*b/(a*a)
    kt,s2 = shape(Signed(c),z)
    s = entropy(z)
    v = z["St"]/s
    return dict(m1=mt,K1=kt,Z1=zt,r=v,r1=s2/s-v*v)


def averages(rows):
    """Bounds for the mean and the u-weighted mean through any part of a bin."""
    v,u = ZERO,ZERO
    out = []
    for i,x in enumerate(rows):
        h,k = (i*v+x)/(i+1),(u*i*i+(2*i+1)*x)/((i+1)**2)
        out.append((hull([h,v]) if i else x, hull([k,u])/2 if i else x/2))
        u,v = k,h
    return out


def stream(c,w,p,q,n):
    rows=[]
    for t,*_ in pieces(p["T"],q["T"],n):
        x=partials(c,w,t)
        z=rates(c,w,x)
        rows.append(dict(z,M=x["P_Td"],K=-x["Ptt"],H=-x["Qtt"],N=x["Q_Td"],
                        U=-x["Pt"],Y=x["Qt"],P=-x["P_d"],Q=-x["Q_d"],T=t))
    avs={k:averages([z[k] for z in rows]) for k in ("K","M","m1","K1")}
    bvs={k:list(reversed(averages([z[k] for z in reversed(rows)]))) for k in ("H","N")}
    d=q["T"]-p["T"]; d=I(max(0,d.lo),d.hi)
    a=-p["P_d"]
    out=[]
    for j,z in enumerate(rows):
        dt=d*I(S*j,S*(j+1))/n
        k,r=avs["K"][j]
        m=avs["M"][j][0]
        h=bvs["H"][j][0]
        b=bvs["N"][j][0]
        k1=avs["K1"][j][1]
        m1=avs["m1"][j][1]
        D=(p["P"]*m-a*dt*(k-r))/k
        T=(p["P"]*m1-a*r-D*k1)/k
        h1=p["P"]*z["Z1"]+z["r1"]*D+z["r"]*T
        A=z["Q"]*k-z["Y"]*m
        B=z["P"]*h+z["U"]*b
        out.append(dict(K=k,H=h,H1=h1,V=D,V1=T,A=A,B=B))
    return out


def section(family,d,i,n):
    c,w=surface(family,d,i) if i<4 else (Signed(FoldStrip(family,d)),Signed(FoldSlope(family,d)))
    f=STAGES[i][3]
    p,q=[station(c,w,k,f(d,k)) if f else peak(c,w,k) for k in ("P","Q")]
    rows=stream(c,w,p,q,n)
    bounds={k:hull([r[k] for r in rows]) for k in rows[0]}
    demand(bounds["H1"].hi<0 and min(bounds[k].lo for k in ("K","H","A","B"))>0,
           "transport "+str(pair(bounds)))
    return dict(delta=d.pair(),T_P=p["T"].pair(),T_Q=q["T"].pair(),
                bins=n,bounds=pair(bounds))


def panel(family,i,report):
    size,n=GRID[i]
    d=STAGES[i][0] if i<4 else I(STAGES[i][0].lo,TIP.hi)
    def visit(l,r,depth=0):
        try:
            z=section(family,I(l,r),i,n*(1+depth//2))
        except ArithmeticError:
            if depth>=6:
                raise
            m=(l+r)//2
            return visit(l,m,depth+1)+visit(m,r,depth+1)
        return [z]
    out=[]
    for j in range(size):
        a=d.lo+(d.hi-d.lo)*j//size
        b=d.lo+(d.hi-d.lo)*(j+1)//size
        out+=visit(a,b)
        report(i,j+1,size,len(out))
    contiguous(out,"delta",d.lo,d.hi)
    return dict(delta=d.pair(),cells=out)


def run(folder,out):
    out.mkdir(exist_ok=True,parents=True)
    status,raw=out/"status.json",out/"transport.json"
    if status.exists() or raw.exists():
        raise FileExistsError(out)
    src=dict(base=BASE,python=platform.python_version(),seed=None,J="-0.2",omega="1",
             grid=GRID,tip=TIP.pair(),scale=S,hashes=hashes(folder))
    info=dict(**src,pid=os.getpid(),start=now(),exit=None,phase="running",complete=0)
    def save():
        status.write_text(json.dumps(info,indent=2)+"\n",encoding="ascii",newline="\n")
    def report(i,k,n,count):
        print(i,k,n,count,flush=True)
        info["complete"]+=1
        save()
    save()
    try:
        family=Family(folder)
        rows=[panel(family,i,report) for i in range(len(GRID))]
        contiguous(rows,"delta",LOW.lo,TIP.hi)
        demand(src["hashes"]==hashes(folder),"source drift")
        result=dict(**src,passed=True,delta=I(LOW.lo,TIP.hi).pair(),panels=rows,
                    scope="Conditional on d < d_fold and the strictly ordered physical "
                          "peaks, for all points between the two maxima. The upper d "
                          "bound only encloses the true fold.")
        raw.write_text(json.dumps(result,indent=2)+"\n",encoding="ascii",newline="\n")
        info.update(end=now(),exit=0,phase="complete",sha256=digest(raw))
    except BaseException:
        info.update(end=now(),exit=1,phase="failed")
        raise
    finally:
        save()


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    run(args.input.resolve(),args.output.resolve())
