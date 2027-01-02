"""Independent spin spectra and Gaussian nonzero-frequency diagnostic.

The auxiliary spin-ring length L controls response and pressure errors only.
The physical N multiplies the action and divides the quadrature variance.
"""
import argparse
from functools import lru_cache
import math
import os
from pathlib import Path

if __name__=="__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from numpy.polynomial import Chebyshev
import scipy
from scipy.special import ndtr, roots_legendre
from scipy.optimize import brentq
from ft_tc_global_report import write, ROOT
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import (ring_states, spectral_table, mode, determinant,
                               SOURCES, zero_field_table)
from ft_tc_scaleup_rings import (blocks, spectrum, thermo, SRC)

CODE = tuple(dict.fromkeys((*SOURCES,*SRC,"return_size_modes")))
BOUND = ROOT/"results/runs/2027-01-02-ft-tc-return/size/quantum.json"
DELTA = .39
GATE = .04
XS = .16
SIZES = (3,5,10,20,30,50,80,100,120,150,180,200,250,300,400,500,600,800,1000,
         1500,2000,3000,5000,10000,30000,60000,100000,300000)


def symmetric_mass(mean,sd,r):
    """P(|Y| > r) for a Gaussian, including leakage toward the other side."""
    return ndtr((mean-r)/sd)+ndtr((-mean-r)/sd)


def fluctuation(table,t,g,cut):
    """log determinant, N times instantaneous-mean displacement variance."""
    # Remove the free high-frequency tail analytically from the second moment.
    bare = .25/np.tanh(.5/t)-t/2
    shifts = [mode(table,1/t,g,1.,j)[0] for j in range(1,cut+1)]
    demand(min(shifts)>=0 and max(shifts)<1, "unstable mode")
    variance = bare+t*sum(a/((1-a)*(1+(2*np.pi*t*j)**2))
                         for j,a in enumerate(shifts,1))
    logz = determinant(table,1/t,g,explicit=cut)[0][0]
    return np.array([logz,variance])


def data(length,aux,temperature):
    x = XS*(.5-.5*np.cos(np.pi*np.arange(25)/24))
    model = blocks(length, DELTA)
    spectra = [spectrum(length,model,np.sqrt(v))[0] for v in x]
    lev = [ring_states(aux,DELTA,np.sqrt(v)) for v in x[::2]]
    curves = []
    for t in temperature:
        energy = np.array([thermo(length,e,t)[0] for e in spectra])
        delta_p = energy[0]-energy
        dynamic = [spectral_table(entry,aux,1/t) for entry in lev]
        # A fixed reference g controls both angular corrections. Update below by
        # the newly fitted coexistence price, without reading the certified arc.
        curves.append((t,delta_p,dynamic))
    return x,curves


def make_profile(x,t,dp,dynamic,degree,cut,dyn):
    pressure = Chebyshev.fit(x,dp,degree)
    pressure -= pressure(0.)
    ask = lambda v: v*pressure.deriv()(v)-pressure(v)
    xs = brentq(ask,.012,.032,xtol=5e-15)
    m = pressure(xs)/xs
    g = 1/(4*np.sqrt(m))
    y = np.array([fluctuation(row,t,g,cut) for row in dynamic])
    lk = Chebyshev.fit(x[::2],y[:,0],8)
    var = Chebyshev.fit(x[::2],y[:,1],8)
    check = fluctuation(zero_field_table(DELTA,1/t),t,g,cut)
    probe = np.linspace(0,XS,501)
    demand(min(m*probe-pressure(probe))>-1e-15 and min(var(probe))>0,"potential")
    demand(pressure.deriv(2)(xs)<0 and pressure.deriv()(0)<m,"two wells")
    meta = dict(T=t,M=float(m),P=float(m*xs),x=float(xs),g=float(g),
                fit_error=float(max(abs(pressure(x)-dp))),
                zero_mode_error=float(max(abs(check-y[0]))),
                mode_fit_error=float(max(max(abs(lk(x[::2])-y[:,0])),
                                          max(abs(var(x[::2])-y[:,1])))),
                variance=([float(var(0)),float(var(xs))] if dyn else None),
                higher_logZ=float(lk(xs)-lk(0)) if dyn else 0.)
    return (t,m,xs,pressure,lk,var,dyn),meta


@lru_cache(None)
def gauss(n):
    return roots_legendre(n)


def distribution(profile,n,order,end):
    """Quadrature over the positive half of the centroid. Include inhomogeneous blur."""
    t,m,xs,pressure,lk,var,dyn = profile
    ystar = np.sqrt(xs*m)
    # Mix a fixed grid and two adaptive grids in the same integration variable.
    widths = [np.sqrt(t*m/(2*n*(m-pressure.deriv()(0)))),
              np.sqrt(-t*m/(4*n*xs*pressure.deriv(2)(xs)))]
    vmax = end*np.sqrt(m)
    edges = [0.,vmax,GATE]
    for y,w in zip((0.,ystar),widths):
        edges.extend(y+i*w for i in (-12,-6,-3,-1,0,1,3,6,12) if 0<y+i*w<vmax)
    edges = np.array(sorted(set(edges)))[:,None]
    a,b = edges[:-1],edges[1:]
    r,u = gauss(order)
    def weight(y):
        x = y*y/m
        return np.exp(n/t*(pressure(x)-y*y)+(lk(x) if dyn else 0.))
    y = ((a+b+(b-a)*r)/2).ravel()
    masses = ((b-a)*u/2).ravel()*weight(y)
    total = masses.sum()
    mean = (masses@(y*y+(var(y*y/m)/n if dyn else 0.)))/total
    demand(total>0 and weight(vmax)<1e-10,"cutoff")
    def above(threshold):
        # Repartition at the requested amplitude and the normal smoothing scale.
        extra = [threshold]
        if dyn:
            sd = math.sqrt(var(threshold**2/m)/n)
            extra.extend(threshold+j*sd for j in (-10,-4,4,10))
        grid = np.sort(np.r_[edges.ravel(), np.clip(extra,0,vmax)])
        l,v = grid[:-1,None],grid[1:,None]
        y = ((l+v+(v-l)*r)/2).ravel()
        weights = ((v-l)*u/2).ravel()*weight(y)
        fractions = (symmetric_mass(y,np.sqrt(var(y**2/m)/n),threshold)
                     if dyn else (y>threshold))
        return float(weights@fractions/total)
    return above,float(mean)


def gates(profile,p0,n,order=24,end=.40):
    above,mean = distribution(profile,n,order,end)
    gate = above(GATE)
    med = brentq(lambda y: above(y)-gate/2,GATE,.14,xtol=1e-13)
    ref = float(profile[1]*profile[2])
    up = above(math.sqrt(p0))
    down = gate-up
    demand(0<gate<1 and 0<up<=gate,"window probability")
    direction = (up-down)*(ref-p0)>0
    budget = None
    if direction:
        bound = 1-(math.sqrt(up)-math.sqrt(down))**2
        budget = math.ceil(math.log(.005)/math.log(bound))
    return dict(N=n,accept=gate,positive=up,negative=down,median=med**2,bias=med**2-ref,
                med_excess=med**2-p0,mean=mean,mean_excess=mean-p0,shots=budget)


def derive(profile,meta,p0,order,end,sizes):
    rows = [gates(profile,p0,n*10**5,order,end) for n in sizes]
    roots = []
    for left,right in zip(rows,rows[1:]):
        def balance(logn):
            above,_ = distribution(profile,math.exp(logn),order,end)
            return above(math.sqrt(p0))-above(GATE)/2
        if left["med_excess"]*right["med_excess"]<0:
            z = brentq(balance,math.log(left["N"]),math.log(right["N"]),xtol=1e-9)
            roots.append(float(math.exp(z)))
    return dict(**meta,roots=roots,order=order,cut=end,rows=rows)


def run():
    exact = verified(BOUND)
    demand(exact["passed"] and float(exact["delta"])==DELTA and
           float(exact["gate"])==GATE, "consistent definition")
    p0 = sum(map(float,exact["P0"]))/2
    rows = []
    for length,aux in ((8,6),(10,8),(12,10)):
        grid,raw = data(length,aux,(.125,.15))
        for t,dp,dyn in raw:
            ref, = [v["main"] for v in exact["records"] if float(v["main"]["T"])==t]
            cases = [(12,32,True,24,.40)]
            if length==12:
                cases += [(12,32,False,24,.40), (10,48,True,36,.37),
                          (12,32,True,40,.40)]
            for degree,cut,use_dynamic,order,end in cases:
                profile,meta = make_profile(grid,t,dp,dyn,degree,cut,use_dynamic)
                result = derive(profile,meta,p0,order,end,SIZES)
                result.update(L=length,aux=aux,dynamic=use_dynamic,
                              pressure_degree=degree,Matsubara=cut)
                result["compare_P"] = [result["P"]-float(u) for u in ref["P"]]
                demand(max(result["compare_P"])>0>min(result["compare_P"]), "pressure check")
                rows.append(result)
                print(length,t,order,use_dynamic,meta["P"],result["roots"],flush=True)
    return dict(**provenance(CODE,[BOUND]),passed=True,P0=p0,numpy=np.__version__,
                scipy=scipy.__version__,threads=1,delta=DELTA,gate=GATE,
                records=rows,scope="Large-N Gaussian diagnostic. The roots are numerical only.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    path = parser.parse_args().output
    demand(not path.exists(), "output exists")
    write(path,run())
