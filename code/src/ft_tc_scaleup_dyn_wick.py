"""Leading non-Gaussian log weight at fixed cavity centroid.

A finite ring and discrete imaginary time define the spin cumulants.
All Wick contractions are deterministic. The next orders in 1/N are
not bounded, and the ring/time extrapolation is a numerical diagnostic.
"""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.fft import fft, fft2, ifft, ifft2
from ft_tc_global_report import write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified
from ft_tc_scaleup_dyn import J,SOURCES,standing_sectors,determinant,spectral_table,ring_states


def eigenblocks(length,delta,h,exchange=J):
    """Each sector retains the phases of its transverse matrix elements."""
    out = []
    for mult,pieces,x in standing_sectors(length):
        diag = np.concatenate([exchange*b.diagonal()+delta*s.diagonal()/2 for b,s in pieces])
        v = np.zeros((len(diag),len(diag)))
        k = x.shape[0]
        v[:k,k:] = x/2
        v[k:,:k] = x.T/2
        e,q = eigh(np.diag(diag)+h*v,driver="evr")
        out.append((mult,e,q.T@(v@q)))
    return out


def kernels(blocks,beta,slices):
    """Ordered central moments at all inequivalent times, before subtraction.

    F4[k][j,l-k] has ordered times 0 <= j <= k <= l < slices.
    """
    if slices<2 or beta<=0:
        raise ValueError("positive temperature and nonzero time modes required")
    m = slices
    start = min(e[0] for _,e,_ in blocks)
    z = sum(mult*np.exp(-beta*(e-start)).sum() for mult,e,v in blocks)
    mean = sum(mult*np.exp(-beta*(e-start))@v.diagonal() for mult,e,v in blocks)/z
    f2 = np.zeros(m)
    f3 = np.zeros((m,m))
    f4 = [np.zeros((k+1,m-k)) for k in range(m)]
    for mult,levels,op in blocks:
        v = (op+op.T)*.5-mean*np.eye(len(levels))
        powers = np.exp(-beta/m*np.arange(m+1)[:,None]*(levels-start))
        pair = (v[None,:,:]*powers[:-1,None,:])@v
        f2 += (mult/z)*np.einsum("kii,ki->k",pair,powers[:0:-1])
        for k in range(m):
            left = (pair[:k+1]*powers[k::-1,None,:]).reshape(k+1,-1)
            right = (pair[:m-k]*powers[m-k:0:-1,:,None]).reshape(m-k,-1)
            f4[k] += (mult/z)*(left@right.T)
            f3[:k+1,k] += (mult/z)*(left@(v*powers[m-k,:,None]).ravel())
    f3 += np.triu(f3,1).T
    demand(np.max(abs(f2[1:]-f2[:0:-1]))<1.e-10,"thermal reflection")
    return f2,f3,f4


def gaussian(f2,length,beta,g,omega=1.):
    """Return discrete log determinant, covariance eigenvalues, minimum gap."""
    m = len(f2)
    q = np.arange(m)
    nu = 2*(m/beta)*np.sin(np.pi*q/m)
    free = 8*g*g*omega/(omega**2+nu**2)
    free[0] = 0.  # static coordinate is external
    chi = (beta/(length*m))*fft(f2).real
    gap = 1-free*chi
    demand(min(gap)>0 and min(chi[1:])>-1.e-10,"dressed bridge stability")
    return float(-.5*np.log(gap).sum()),(m/beta)*free/gap,float(min(gap))


def contractions(kern,length,beta,cov):
    """Wick averages of the quartic and half the squared cubic term."""
    f2,f3,f4 = kern
    m = len(f2)
    step = beta/m
    c = ifft(cov).real
    def pairings(values,j,k,l):
        return values[j]*values[l-k]+values[k]*values[l-j]+values[l]*values[k-j]
    total = 0.
    for k in range(m):
        j,l = np.ogrid[:k+1,k:m]
        # Order j,k,l only; time zero is already fixed by translation.
        mult = np.where(j==l,1,np.where((j==k)|(k==l),3,6))
        connected = f4[k]-pairings(f2,j,k,l)
        total += np.sum(mult*connected*pairings(c,j,k,l))
    q = np.arange(m)
    spectrum = cov[:,None]*cov[None,:]*cov[(q[:,None]+q[None,:])%m]
    cubic = np.sum(f3*ifft2(fft2(f3)*spectrum).real)
    return float(step**4*m*total/(24*length)),float(step**6*m*cubic/(12*length**2))


def correction(blocks,length,beta,g,slices,omega=1.):
    kern = kernels(blocks,beta,slices)
    logz,cov,gap = gaussian(kern[0],length,beta,g,omega)
    a4,a33 = contractions(kern,length,beta,cov)
    demand(a33>=-1.e-12,"squared cubic")
    return dict(m=slices,logZ=logz,gap=gap,A4=a4,A33=a33,A=a4+a33)


B_STEP = .0005
W_STEP = .0001
DEFAULT = Path(__file__).resolve().parents[2]/"results"/"runs"/"2027-01-01-ft-tc-scaleup"/"dyn"


def extrapolate(a,b,c):
    """Cancel the 1/m^2 and 1/m^4 terms of three successive time grids."""
    return (a-20*b+64*c)/45


def slopes(blocks,length,beta,g,slices):
    """Centrally differentiated A(h), with h, g held fixed."""
    ker = kernels(blocks,beta,slices)
    def value(om):
        _,cov,_ = gaussian(ker[0],length,beta,g,om)
        return sum(contractions(ker,length,beta,cov))
    a = value(1.)
    energy = (correction(blocks,length,beta-B_STEP,g,slices)["A"]-
              correction(blocks,length,beta+B_STEP,g,slices)["A"])/(2*B_STEP)
    photon = (value(1-W_STEP)-value(1+W_STEP))/(2*W_STEP*beta)
    return np.array([a,energy,photon])


def point(delta,h,beta,g):
    rows = []
    for length,stop in ((6,256),(8,128),(10,64)):
        blocks = eigenblocks(length,delta,h)
        exact = determinant(spectral_table(ring_states(length,delta,h),length,beta),beta,g,
                            explicit=36)[0][0]
        levels = [correction(blocks,length,beta,g,m) for m in (16,32,64,128,256) if m<=stop]
        ext = []
        for i in range(len(levels)-2):
            values = {key:extrapolate(*(v[key] for v in levels[i:i+3]))
                      for key in ("logZ","A4","A33","A")}
            values["logZ_error"] = values["logZ"]-exact
            ext.append(values)
        if length==8:
            arrays = [slopes(blocks,length,beta,g,v["m"]) for v in levels]
            low,fine = extrapolate(*arrays[:3]),extrapolate(*arrays[1:])
            demand(abs(fine[0]-ext[-1]["A"])<1.e-12,"same A in slope and coefficient")
        rows.append(dict(L=length,exact_gaussian=float(exact),grids=levels,richardson=ext))
    def drift(i,j,k):
        return rows[i]["richardson"][k]["A"]-rows[j]["richardson"][k]["A"]
    return dict(h=h,rows=rows,L10_minus_8=drift(2,1,0),L8_minus_6=drift(1,0,0),
                L6_last_step=rows[0]["richardson"][2]["A"]-rows[0]["richardson"][1]["A"],
                L8_correction=fine.tolist(),L8_change=(fine-low).tolist())


def run(folder=DEFAULT):
    files = [folder/"dynamic.json",folder/"extension.json"]
    cases = {}
    for f in files:
        for delta,anchors in verified(f)["cases"].items():
            cases[delta] = {}
            for label,s in anchors.items():
                t,g,h = s["T"],s["g"],math.sqrt(s["x_ref"])
                pair = [point(float(delta),hh,1/t,g) for hh in (0.,h)]
                contrast = np.subtract(pair[1]["L8_correction"],pair[0]["L8_correction"])
                cases[delta][label] = dict(T=t,g=g,points=pair,contrast=contrast.tolist(),
                                          gaussian_log_ratio=s["log_weight_shift"])
                print(delta,label,"delta A,E,n",contrast,flush=True)
    points = [p for section in cases.values() for z in section.values() for p in z["points"]]
    cross = max(abs(p["rows"][1]["richardson"][1]["logZ_error"]) for p in points)
    min_gap = min(k["gap"] for p in points for row in p["rows"] for k in row["grids"])
    demand(cross<1.e-5 and min_gap>.20,"Gaussian cross-check")
    demand(all(p["rows"][1]["grids"][-1]["A33"]<1.e-20 for p in points if p["h"]==0.),
           "cubic parity at zero")
    return dict(**provenance((*SOURCES,"scaleup_dyn_wick"),files),passed=True,
                numpy=np.__version__,scipy=scipy.__version__,cases=cases,
                beta_step=B_STEP,omega_step=W_STEP,cross_max=cross,min_gap=min_gap,
                columns=["A","-d_beta A","-T d_omega A"],
                scope="Leading formal 1/N coefficient at fixed physical h. Main values L=8 "
                      "Richardson M=32,64,128. No bound on omitted higher orders.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=DEFAULT)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
