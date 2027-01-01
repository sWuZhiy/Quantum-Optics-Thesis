"""Four publication draft panels from audited FT-TC records (no new fits)."""
import argparse
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq

from ft_tc_scale_field import provenance
from ft_tc_global_report import sha,write

NAVY="#16344c"
GRAY="#556a78"
GRID="#d9e3e8"
TEAL="#00796f"
RED="#bf4821"
BLUE="#2264a4"
LIGHT="#e3f3f0"
LRED="#fcece5"
DATA=[]


def style():
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,
        "axes.labelcolor":NAVY,"text.color":NAVY,"axes.edgecolor":"#a9bdc7",
        "axes.spines.top":False,"axes.spines.right":False,
        "axes.titleweight":"bold","axes.titlepad":11,"axes.labelpad":7,
        "axes.titlelocation":"left","axes.titlesize":11.5,"xtick.color":GRAY,
        "ytick.color":GRAY,"xtick.major.size":3,"ytick.major.size":3,
        "axes.axisbelow":True,"legend.frameon":False,"mathtext.fontset":"dejavusans",
        "lines.solid_capstyle":"round","svg.hashsalt":"fttc-20270102"})


def record(root,key):
    path=root/(key+".json")
    v=json.loads(path.read_bytes())
    if not v["passed"]:raise ArithmeticError(key)
    DATA.append(path)
    return v


def val(v):
    return np.mean(list(map(float,v))) if isinstance(v,list) else float(v)


def heading(fig,title,legend):
    fig.text(.078,.945,title,size=16.2,weight="bold",ha="left",va="top")
    fig.text(.078,.874,legend,size=10.5,ha="left",va="top",color=GRAY)


def phase(folder):
    co=record(folder,"roots/roots")["bands"]
    samples=record(folder,"levels/profile")["bands"]
    fig,ax=plt.subplots(2,2,figsize=(10.8,6.85),sharex="col",
             gridspec_kw=dict(height_ratios=(1.1,1)))
    fig.subplots_adjust(left=.097,right=.972,top=.765,bottom=.14,hspace=.19,wspace=.28)
    heading(fig,"Two routes into and out of superradiance",
            "Temperature sweeps at fixed coupling. Each point inside the window uses a global free-energy comparison.")
    for i,(side,main) in enumerate(zip(samples,co,strict=True)):
        l,bot=ax[:,i]
        data=side["points"]
        a,b=[main["sections"][1][k] for k in ("entry","exit")]
        t1,t2=(val(v["T"]) for v in (a,b))
        x=np.array([t1,*[val(v["T"]) for v in data],t2])
        dx=t2-t1
        p0,p1=val(a["P"]),val(b["P"])
        p=1.e3*np.array([p0,*[val(v["P"]) for v in data],p1])
        factor=1.e8 if i==0 else 1.e10
        e=np.array([0.,*[-val(v["D"])*factor for v in data],0.])
        col=RED if not i else TEAL
        for j,panel in enumerate([l,bot]):
            panel.axvspan(t1,t2,color=(LRED,LIGHT)[i],lw=0)
            for temp in (t1,t2):
                panel.axvline(temp,color=col,lw=.8,ls="--",alpha=.7)
            panel.set_xlim(t1-.16*dx,t2+.16*dx)
            panel.grid(axis="y",color=GRID,lw=.65)
            panel.hlines(0,t1-.16*dx,t1,color=NAVY,lw=1.8)
            panel.hlines(0,t2,t2+.16*dx,color=NAVY,lw=1.8)
            y=(p,e)[j]
            panel.plot(x,y,color=col,lw=1.6,marker="o",ms=3.0)
            panel.set_ylim(-.055*y.max(),1.25*y.max())
            panel.set_yticks(([0,2,4,6] if not i else [0,.05,.1,.15]) if not j
                             else ([0,1,2,3] if not i else [0,.5,1,1.5,2]))
        if not i:
            for xc,yc in [(t1,p[0]),(t2,p[-1])]:
                l.plot([xc,xc],[0,yc],ls=":",color=col,lw=2.1)
                l.scatter([xc,xc],[0,yc],s=32,ec=col,fc="white",zorder=5)
        for xc in (t1,t2):
            l.text(xc,1.1*p.max(),f"{xc:.6f}",color=col,size=9.2,ha="center")
        l.text(.5,.14,"superradiant",color=col,weight="bold",ha="center",transform=l.transAxes)
        head=("a   Two discontinuities","b   Two continuous onsets")[i]
        l.set_title(head+"   "+rf"$\Delta={float(side['d']):.2f}$")
        l.set_ylabel(r"$10^3\,\varphi_{\rm eq}^2$")
        bot.set_ylabel((r"$-10^8\,D_{\rm eq}$" if not i else r"$-10^{10}\,D_{\rm eq}$"))
        bot.set_xlabel(r"Temperature  $T$     "+rf"$(g={val(side['g']):.7f})$")
        ticks=([.207,.208,.209,.2098] if not i else [.2175,.21775,.218,.21825])
        bot.set_xticks(ticks,[f"{t:.5f}".rstrip("0") for t in ticks])
        bot.text(.5,.2,rf"$\Delta T={dx:.8f}$",ha="center",weight="bold",
                 color=NAVY,transform=bot.transAxes,
                 bbox=dict(boxstyle="round,pad=.26",fc="white",ec="none",alpha=.94))
    fig.text(.078,.025,"Free energy is relative to the normal state. Open circles indicate coexistence. Vertical scales differ between columns.",
             color=GRAY,size=9.3)
    return fig


def universal(q,t,rho=0):
    def f(y):
        z=y*y
        return np.exp(-z*((t-q*z)**2+(1-q*q)*z*z+rho))*np.array([1.,z,z*z])
    a,b,c=quad_vec(f,0.,5.,epsabs=1.e-12,epsrel=2.e-12)[0]
    return 1-a*c/(3*b*b)


def zero(b):
    # For visualization only. Proof uses integer endpoint comparisons.
    def fun(p):
        def f(x):
            z=x*x
            return np.exp(-z*(b**3*(z-1)**2+p))*np.array([1.,z,z*z])
        a,u,v=quad_vec(f,0,12,epsabs=1.e-12,epsrel=2.e-12,points=[.5,1.,1.5])[0]
        return a*v-3*u*u
    return brentq(fun,.4,4)


def family(folder):
    d=record(folder,"readout/limit")
    record(folder,"readout/family")
    q=val(d["q"])
    fig,(a,c)=plt.subplots(1,2,figsize=(11,5.95))
    fig.subplots_adjust(left=.083,right=.976,bottom=.18,top=.73,wspace=.255)
    heading(fig,"A negative Binder ratio without a phase switch",
            r"Single-mode scaling density   $\propto \exp[-y^6+2b y^4-A y^2]$     ·     $b=\sqrt{\Lambda}\,t$     ·     $A=t^2+\rho$")
    a.set_title("a   Boundary for a change of sign")
    x=np.geomspace(.14,7.,115)
    y=np.array([zero(z) for z in x])
    a.set_xscale("log")
    a.fill_between(x,y,4.12,color=LRED)
    a.fill_between(x,0,y,color=LIGHT)
    a.plot(x,y,color=NAVY,lw=2.4)
    a.plot(x,x**3*(1/(q*q)-1),color=RED,lw=1.9,ls="--")
    t=val(d["events"][3]["cold"])
    a.scatter([q*t],[q*(1-q*q)*t**3],s=46,ec="white",fc=RED,zorder=5)
    a.set_xlim(x[0],x[-1])
    a.set_xticks([.2,.5,1.,2.,5.],["0.2","0.5","1","2","5"])
    a.minorticks_off()
    a.set_ylim(0,4.12)
    a.set_yticks([0,np.log(2),2,3,3.75],["0",r"$\ln 2$","2","3",r"$15/4$"])
    a.text(.19,2.1,r"$U>0$",color=TEAL,size=13,weight="bold")
    a.text(3.4,3.14,r"$U<0$",color=RED,size=13,weight="bold")
    a.text(.21,.57,"Chain path",color=RED,fontsize=10)
    a.annotate("",xy=(1.16,.49),xytext=(.61,.61),arrowprops=dict(arrowstyle="->",color=RED))
    a.set_xlabel(r"Quartic field  $b$")
    a.set_ylabel(r"Scaled detuning  $b(A-b^2)$")
    c.set_title("b   Cooling from the thermal intersection")
    tx=np.linspace(0,5.25,159)
    for rho,col,ls,lbl in ((0,NAVY,"-",r"Chain, $\rho=0$"),(.6,TEAL,"--",r"Detuned, $\rho=0.6$")):
        yy=np.array([universal(q,u,rho) for u in tx])
        c.plot(tx,yy,color=col,lw=2.2,ls=ls,label=lbl)
    c.axhline(0,color=GRAY,lw=.9)
    c.grid(axis="y",color=GRID,lw=.7)
    c.set_xlim(0,5.25)
    c.set_ylim(-1.55,.55)
    c.legend(loc="lower right",fontsize=9.2)
    c.set_xlabel(r"Cold offset  $t=(T_*-T)N^{1/3}/r$")
    c.set_ylabel(r"$U=1-\langle y^4\rangle/(3\langle y^2\rangle^2)$")
    for j in (3,5):
        event=d["events"][j]
        u,v=val(event["cold"]),val(event["U"])
        c.scatter([u],[v],color=RED,ec="white",s=45,zorder=6)
        point=((3.49,.218) if j==3 else (1.30,-1.25))
        c.annotate((f"Zero at {u:.3f}" if j==3 else f"Minimum\n{v:.3f}"),
                   (u,v),point,ha="center",color=NAVY,fontsize=9.7,arrowprops=dict(arrowstyle="-",color=GRAY))
    fig.text(.078,.046,r"Curves show the scaling limit. The detuned potential has a single minimum throughout the displayed range.   $\Lambda=0.76227549$",
             size=9.5,color=GRAY)
    return fig



def trade(folder):
    from ft_tc_crossing_strip_low_direct import Direct,box,point
    co=record(folder,"strip/low-direct")
    plans=record(folder,"strip/trade")["rows"]
    targets=record(folder,"strip/design")["absolute"]["0.3985"]
    curve=Direct([[box(v) for v in row] for row in co['curves']])
    m=co["values"]
    j=co["joint"]
    fig,(a,c)=plt.subplots(1,2,figsize=(11.5,5.92))
    fig.subplots_adjust(left=.081,right=.969,top=.738,bottom=.195,wspace=.287)
    heading(fig,"Choosing a common temperature for two signals",
            "Along first-order coexistence, the optical jump peaks before the heat. The coupling follows the phase boundary.")
    a.set_title(r"a   Two peak temperatures at $\Delta=0.398$")
    x=np.linspace(.1,.16173,135)
    data=[curve.arc(point(f"{t:.10f}")) for t in x]
    for k,col,ls,lab in (("P",TEAL,"-",r"Optical  $P/P_{\max}$"),
                         ("Q",RED,"--",r"Heat  $Q/Q_{\max}$")):
        xc=val(m['T_'+k])
        y=[val(row[k].pair())/val(m["peak_"+k]) for row in data]
        a.plot(x,y,color=col,ls=ls,lw=2.2,label=lab)
        a.scatter([xc],[1],color=col,ec="white",s=43,zorder=4)
        a.text(xc,1.042,f"{xc:.5f}",ha="center",color=col,fontsize=10)
    a.set_xlim(.1,.162)
    a.set_xticks(np.arange(.1,.161,.01))
    a.set_ylim(0,1.149)
    a.set_xlabel("Temperature  $T$")
    a.set_ylabel("Fraction of the individual maximum")
    a.legend(loc="lower center",bbox_to_anchor=(.46,.065),fontsize=10)
    a.grid(axis="y",color=GRID,lw=.7)
    xc,yc=val(j["T"]),val(j["relative"])
    a.scatter([xc],[yc],color=NAVY,ec="white",s=46,zorder=6)
    a.annotate(f"Both at {yc:.2%}\n$T={xc:.5f}$",(xc,yc),(.14,.52),ha="center",
               color=NAVY,fontsize=10,arrowprops=dict(arrowstyle="-",color=GRAY),
               bbox=dict(boxstyle="round,pad=.17",ec="none",fc="white",alpha=.86))
    c.set_title("b   Absolute signals at first feasible field")
    pp,qq=[val(targets["target"][k]) for k in "PQ"]
    c.axvspan(1,1.09,ymin=(1-.28)/(1.34-.28),ymax=1,color=LIGHT)
    c.axhline(1,color=GRAY,lw=.85,ls="--")
    c.axvline(1,color=GRAY,lw=.85,ls="--")
    for tag,col,shift in [("thermal",TEAL,(-14,0)),("equal",NAVY,(-14,0)),("optical",RED,(13,0))]:
        w=plans[tag]
        p,q=val(w["first"]["P"])/pp,val(w["first"]["Q"])/qq
        label="{:.0%} / {:.0%}".format(*map(float,w["target"]))
        c.scatter([p],[q],ec="white",fc=col,s=75,zorder=5)
        c.annotate(label+"\n"+rf"$\Delta={val(w['delta']):.6f}$",
                   (p,q),shift,textcoords="offset points",color=col,va="center",size=10.4,
                   ha="right" if shift[0]<0 else "left")
    c.set_xlim(.47,1.09)
    c.set_ylim(.28,1.34)
    c.set_xlabel(r"Optical jump relative to target  $P/(8\times10^{-4})$")
    c.set_ylabel(r"Heat relative to target  $Q/(2\times10^{-6})$")
    fig.text(.078,.047,r"Each pair gives the required optical / heat retention. Only the 85% / 95% choice satisfies both absolute targets among the three.",
             size=9.55,color=GRAY)
    return fig


def one_well(folder):
    num=record(folder,"numerical/summary")
    expanded=record(folder,"numerical/extended")
    points=record(folder,"quadrature/turnback")
    rounded=record(folder,"quadrature/rounded")
    rows=rounded["rows"]+points["rows"]
    fig,(a,c)=plt.subplots(1,2,figsize=(11.5,5.95),gridspec_kw=dict(width_ratios=(1.43,1)))
    fig.subplots_adjust(left=.085,right=.97,top=.738,bottom=.2,wspace=.29)
    heading(fig,"A finite-size dip in a single thermodynamic well",
            r"Fixed $\Delta=0.04482$ and $g=0.427$.   The equilibrium displacement is zero at both temperatures.")
    a.set_title("a   Instantaneous cavity quadrature")
    a.axhline(0,color=GRAY,lw=1)
    a.grid(axis="y",color=GRID,lw=.7)
    for j,curve in enumerate(num["curves"]):
        col=(BLUE,RED)[j]
        temp=curve["T"]
        a.plot(curve["n"],curve["U"],color=col,lw=2,zorder=2,
               label=rf"$T={temp}$",ls=("-","--")[j])
        r=[v for v in expanded["rows"] if v["T"]==temp]
        a.scatter([v["n"] for v in r],[v["moments"][2] for v in r],
                s=20,fc="white",ec=col,zorder=4,lw=1.25)
        key=("cold","hot")[j]
        for row in rows:
            low,high=map(float,row[key]["proof"]["U"])
            a.vlines(row["N"],low,high,color=col,lw=5,zorder=1,alpha=.58)
    a.legend(loc="lower right",fontsize=10)
    a.set_xlabel("Number of spins  $N$")
    a.set_xscale("log")
    a.set_xlim(90,145000)
    a.set_xticks([100,350,1000,5000,20000,100000],["100","350","1k","5k","20k","100k"])
    a.minorticks_off()
    a.set_ylim(-1.17,.47)
    a.set_yticks([-1,-.75,-.5,-.25,0,.25])
    a.set_ylabel("Binder ratio  $U_N$")
    a.text(10100,-.325,r"Bound includes zero at $N=5000$",color=GRAY,ha="center",fontsize=9.2)
    a.annotate("",xy=(5000,-.15),xytext=(7700,-.26),arrowprops=dict(arrowstyle="-",color=GRAY))
    c.set_title("b   Signs and fitted jumps at $T=0.16$")
    c.axhline(0,ls="--",lw=.85,color=GRAY)
    c.set_xscale("log")
    c.set_xlim(.0004,.107)
    c.set_ylim(-1.17,.47)
    c.set_ylabel("Binder ratio  $U_N$")
    c.set_xlabel(r"Apparent jump  $P_{\rm fit}$")
    c.set_xticks([.001,.005,.01,.05],["0.001","0.005","0.01","0.05"])
    c.minorticks_off()
    c.grid(color=GRID,lw=.62)
    for r in points["cold_summary"]:
        x,y=map(float,r["P"])
        l,h=map(float,r["U"])
        c.fill_between([x,y],l,h,fc="#c1dfec",ec=BLUE,lw=1.4,zorder=3)
        c.text(np.sqrt(x*y),h+(.036 if r['N']==350 else .076),f"{r['N']}",ha="center",fontsize=9.5,color=NAVY)
    c.text(.00054,-1.05,"Boxes show bounds.\nLabels give $N$.",color=GRAY,size=9.1)
    fig.text(.078,.073,"Left panel shows Gaussian estimates (lines), imaginary-time reweighting (circles) and quantum bounds (bars).",size=9.45,color=GRAY)
    fig.text(.078,.034,"Fitting two moments after Gaussian subtraction gives a spurious jump that shrinks even as the dip deepens.",size=9.45,color=GRAY)
    return fig


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    style()
    args.output.mkdir(parents=True,exist_ok=True)
    for plot in (phase,family,trade,one_well):
        DATA.clear()
        fig=plot(args.input.resolve())
        files=[]
        for fmt in ("png","svg"):
            path=args.output/(plot.__name__+"."+fmt)
            if path.exists():raise FileExistsError(path)
            fig.savefig(path,dpi=166,metadata={"Date":None} if fmt=="svg" else None)
            files.append(path.resolve())
        plt.close(fig)
        code=["crossing_plot","scale_field","global_report"]
        if plot is trade:code.append("crossing_strip_low_direct")
        v=provenance(code,[*DATA,*files])
        write(args.output/(plot.__name__+".json"),dict(**v,passed=True,
              matplotlib=mpl.__version__,numpy=np.__version__,figure=files[0].name,
              sha256=sha(files[0]),scope="Panel provenance. See the underlying certificates for claims."))
