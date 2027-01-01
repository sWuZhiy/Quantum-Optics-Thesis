"""Finite periodic quantum spin-cavity Gibbs marginal, without a static saddle."""
import argparse
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess

if __name__ == "__main__":
    # Limit BLAS before importing any package that initializes its runtime.
    for option in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[option] = "1"

import numpy as np
import scipy
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
J = -.2


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


@lru_cache(maxsize=6)
def sectors(n):
    """Real dihedral sectors, each split by spin excitation parity."""
    if n < 3 or n > 10:
        raise ValueError("use 3 to 10 spins")
    dim = 1 << n
    states = np.arange(dim)
    rot = ((states << 1) % dim) | (states >> (n-1))
    mirror = np.array([int(f"{s:0{n}b}"[::-1],2) for s in range(dim)])
    pop = np.array([s.bit_count() for s in range(dim)])
    bonds = n-2*pop[states ^ rot]
    unused = np.ones(dim,dtype=bool)
    orbits = []
    for s in range(dim):
        if unused[s]:
            row = []
            while unused[s]:
                row.append(s)
                unused[s] = False
                s = rot[s]
            orbits.append(row)

    def basis(k, parity, paired):
        # Real cos and sin harmonics span both momenta when k and -k differ.
        cols = []
        for row in orbits:
            if pop[row[0]] % 2 != parity or k*len(row) % n:
                continue
            angles = 2*np.pi*k*np.arange(len(row))/n
            for f in ((np.cos,np.sin) if paired else (np.cos,)):
                u = np.zeros(dim)
                u[row] = f(angles)*np.sqrt((2 if paired else 1)/len(row))
                cols.append(u)
        if not cols:
            empty = np.empty((dim,0))
            return empty,empty
        q = np.stack(cols,axis=1)
        w,v = eigh(q.T@q[mirror])
        require(np.max(np.abs(np.abs(w)-1)) < 1e-12,"reflection")
        return q@v[:,w>0], q@v[:,w<0]

    blocks = []
    for k in range(n//2+1):
        paired = (2*k)%n != 0
        halves = [basis(k,p,paired) for p in (0,1)]
        for sign in ((0,) if paired else (0,1)):
            u,v = [pair[sign] for pair in halves]
            if not (u.size or v.size):
                continue
            energy = [(q.T@(bonds[:,None]*q),q.T@((2*pop-n)[:,None]*q))
                      for q in (u,v)]
            mixing = u.T@sum(v[states^(1<<j)] for j in range(n))
            # A quarter-turn within the k,-k doublet interchanges reflection
            # signs. It acts only on spins and commutes with all three terms.
            blocks.append((2 if paired else 1,energy,mixing))
    require(sum(m*sum(x.shape) for m,_,x in blocks)==dim,"dimension")
    return blocks


def marginal(n,d,g,t,levels):
    """Full Gibbs trace of the oscillator projected onto n_ph = 0,...,levels-1."""
    if levels < 2 or t <= 0:
        raise ValueError("positive T and at least two levels required")
    ref = np.inf
    total = np.zeros((levels,levels))
    blocks = []
    for mult,energy,x in sectors(n):
        spin = [J*b+d*m/2 for b,m in energy]
        for parity in (0,1):
            dims = [x.shape[(j+parity)%2] for j in range(levels)]
            starts = np.cumsum([0]+dims)
            size = int(starts[-1])
            blocks.append((mult,size))
            h = np.zeros((size,size),order="F")
            for j,w in enumerate(dims):
                s = (j+parity)%2
                a,b = starts[j:j+2]
                h[a:b,a:b] = spin[s]+j*np.eye(w)
                if j:
                    # eigh reads only the lower triangle.
                    h[a:b,starts[j-1]:a] = g*np.sqrt(j/n)*(x if s==0 else x.T)
            e,vec = eigh(h,overwrite_a=True,check_finite=False,driver="evd")
            if e[0] < ref:
                total *= np.exp((e[0]-ref)/t)
                ref = float(e[0])
            vec *= np.exp((ref-e)/(2*t))
            for p in (0,1):
                if not dims[p]:
                    continue
                ids = np.arange(p,levels,2)
                z = np.stack([vec[starts[j]:starts[j+1]] for j in ids])
                z = z.reshape(len(ids),-1)
                total[np.ix_(ids,ids)] += mult*(z@z.T)
    require(sum(m*k for m,k in blocks)==levels*(1<<n),"all states")
    z = total.trace()
    rho = total/z
    require(abs(rho.trace()-1)<2e-13 and eigvalsh(rho)[0]>-1e-12,"normalization")
    return rho,float(ref-t*np.log(z)),blocks


def density(rho,n,phi):
    """Continuous quadrature POVM on a truncated state. Return p(phi), p'(phi)."""
    r = np.sqrt(2*n)
    q = np.asarray(phi,dtype=float)*r
    u = np.empty((len(rho),)+q.shape)
    u[0] = np.pi**(-.25)*np.exp(-q*q/2)
    u[1] = np.sqrt(2)*q*u[0]
    for j in range(1,len(rho)-1):
        u[j+1] = (np.sqrt(2)*q*u[j]-np.sqrt(j)*u[j-1])/np.sqrt(j+1)
    du = -q*u
    for j in range(1,len(rho)):
        du[j] += np.sqrt(2*j)*u[j-1]
    v = rho@u
    return r*np.sum(v*u,axis=0),2*r*r*np.sum(v*du,axis=0)


def stats(rho,n,step=.001):
    m = len(rho)
    # Two additional states recover the infinite-oscillator fourth moment.
    a = np.diag(np.sqrt(np.arange(1,m+2)),1)
    u = (a+a.T)/(2*np.sqrt(n))
    u2 = u@u
    var = np.trace(rho@u2[:m,:m])
    fourth = np.trace(rho@(u2@u2)[:m,:m])
    xs = np.arange(round(4/step)+1)*step
    p,grad = density(rho,n,xs)
    mass = 2*np.trapezoid(p,xs)
    moment = 2*np.trapezoid(p*xs**2,xs)
    require(abs(mass-1)<1e-10 and abs(moment-var)<1e-10,"quadrature grid")
    peaks = []
    if grad[1] < 0:
        peaks.append(0.)
    for i in np.where((grad[:-1]>0)&(grad[1:]<=0))[0]:
        root = brentq(lambda y:density(rho,n,y)[1],xs[i],xs[i+1])
        if density(rho,n,root)[0] > 1.e-8*np.max(p):
            peaks.append(root)
    weights = np.diag(rho)
    return dict(p0=float(p[0]),peak_locations_nonnegative=peaks,
                p0_over_max=float(p[0]/max(density(rho,n,y)[0] for y in peaks)),
                mean_n=float(weights@np.arange(m)),rms_phi=float(np.sqrt(var)),
                binder=float(1-fourth/(3*var**2)),top_two=float(weights[-2:].sum()),
                grid_normalization_error=float(abs(mass-1)),grid_second_error=float(abs(moment-var)))


def distance(a,b):
    """Trace distance after embedding into a common Fock space."""
    m = max(len(a),len(b))
    c = np.zeros((m,m))
    c[:len(a),:len(a)] = a
    c[:len(b),:len(b)] -= b
    return float(np.abs(eigvalsh(c)).sum()/2)


def central_curvature(rho,n):
    """Use derivatives of normalized oscillator wavefunctions at the origin."""
    m = len(rho)
    psi = np.zeros(m)
    psi[0] = np.pi**(-.25)
    for j in range(2,m,2):
        psi[j] = -np.sqrt((j-1)/j)*psi[j-2]
    grad = np.r_[0.,np.sqrt(2*np.arange(1,m))*psi[:-1]]
    hess = -(2*np.arange(m)+1)*psi
    return float(2*(2*n)**1.5*(grad@rho@grad+hess@rho@psi))


def crossover(n,d,t,levels):
    def curvature(g):
        return central_curvature(marginal(n,d,g,t,levels)[0],n)
    grid = np.linspace(.54,.78,7)
    y = [curvature(g) for g in grid]
    hits = [j for j in range(len(y)-1) if y[j]*y[j+1]<0]
    require(len(hits)==1 and y[0]<0<y[-1],"grid crossings")
    j = hits[0]
    location = brentq(curvature,grid[j],grid[j+1],xtol=2.e-10)
    return dict(levels=levels,g=location,sampled_g=grid.tolist(),curvature=y)


def discrimination(rho,sigma,n):
    """Two known preparations, equal prior. Measurements access only the cavity."""
    def factor(a):
        vals,vec = eigh(a)
        require(vals.min()>-1e-12,"positive marginal")
        return vec*np.sqrt(np.maximum(vals,0))
    overlap = float(np.linalg.svd(factor(rho).T@factor(sigma),compute_uv=False).sum())
    require(0<overlap<1,"distinct nonorthogonal hypotheses")
    shot = distance(rho,sigma)
    # Necessary number of independent copies to attain <=5% error even with
    # joint quantum readout, by purifying the two states.
    out = dict(trace_distance=shot,equal_prior_success=(1+shot)/2,
               root_fidelity=overlap,min_copies_5pct=int(np.ceil(np.log(.19)/(2*np.log(overlap)))))
    for kind,step in (("number",None),("phi",.001),("phi_fine",.0005)):
        if step is None:
            a,b = np.diag(rho),np.diag(sigma)
            integrate = np.sum
        else:
            grid = np.linspace(-4,4,round(8/step)+1)
            a,b = [density(z,n,grid)[0] for z in (rho,sigma)]
            require(min(a.min(),b.min())>-1e-12,"negative density")
            integrate = lambda y:np.trapezoid(y,grid)
        tv = float(integrate(abs(a-b))/2)
        eps = float(integrate((np.sqrt(np.maximum(a,0))-np.sqrt(np.maximum(b,0)))**2)/2)
        require(0<eps<1 and tv<shot+1e-8 and eps<=1-overlap+1e-10,"data processing")
        # Sufficient copies to reach <=5% for likelihood readout of this observable.
        out[kind] = dict(total_variation=tv,one_minus_overlap=eps,
                         sufficient_copies_5pct=int(np.ceil(np.log(.1)/np.log1p(-eps))))
    return out


def sample(n,delta,peak,g,t,jump,cuts):
    trace = []
    states = []
    for levels in cuts:
        rho,free,blocks = marginal(n,float(delta),g,t,levels)
        changes = distance(states[-1],rho) if states else None
        s = stats(rho,n)
        trace.append(dict(levels=levels,free_energy=free,trace_change=changes,
                          curvature=central_curvature(rho,n),**s))
        states.append(rho)
    fine = stats(rho,n,step=.0005)
    require(len(fine["peak_locations_nonnegative"])==len(s["peak_locations_nonnegative"])
            and np.allclose(fine["peak_locations_nonnegative"],s["peak_locations_nonnegative"],
                            atol=1e-8,rtol=0),"density maxima under refinement")
    if jump is not None:
        require(changes<1e-7 and s["top_two"]<1e-15,"increase Fock space")
        require(len(trace[-2]["peak_locations_nonnegative"])==
                len(s["peak_locations_nonnegative"]),"recheck mode locations")
    grid = np.linspace(0,2,401)
    y = density(rho,n,grid)[0]
    rec = dict(N=n,delta=delta,peak=peak,g=g,T=t,phi_jump=jump,levels=levels,**s,
               curvature=central_curvature(rho,n),p_n=np.diag(rho).tolist(),
               p_phi=y.tolist(),blocks=blocks,cutoffs=trace,
               refined_peaks=fine["peak_locations_nonnegative"],
               rho_upper_same_parity=[rho[i,i::2].tolist() for i in range(levels)])
    if jump is not None:
        rec.update(p_jump_over_center=float(density(rho,n,jump)[0]/s["p0"]),
                   jump_over_rms=jump/s["rms_phi"])
    return rec,states


def run():
    # Fixed nominal settings near each extremum. No thermodynamic values
    # besides T, g, delta enter the finite-ring Hamiltonian or Gibbs trace.
    cases = {
        "0.4001": {"P":(.5477100124,.12555214,.0092001),
                    "Q":(.5476954645,.13042090,.0086376)},
        "0.4002": {"P":(.5477328001,.125581935,.0055898),
                    "Q":(.5477265634,.127826687,.0054105)},
    }
    sizes = (4,6,8,10)
    cuts = (16,24,30)
    rows,pairs,cross = [],[],[]
    for delta in ("0.4001","0.4002"):
        for n in sizes:
            cache = {}
            for name in ("P","Q"):
                g,t,jump = cases[delta][name]
                require(g>0 and jump>0 and t>0,"target")
                row,cache[name] = sample(n,delta,name,g,t,jump,cuts)
                rows.append(row)
                print(delta,n,name,row["rms_phi"],row["peak_locations_nonnegative"],
                      row["cutoffs"][-1]["trace_change"],flush=True)
            earlier,final = [discrimination(cache["P"][j],cache["Q"][j],n) for j in (-2,-1)]
            pairs.append(dict(N=n,delta=delta,levels=cuts[-1],**final,
                              previous=dict(levels=cuts[-2],**earlier)))
    delta = "0.4001"
    t = cases[delta]["P"][1]
    for n in sizes[:-1]:
        cross.append(dict(N=n,T=t,delta=delta,
                          rows=[crossover(n,float(delta),t,m) for m in (20,26)]))
    for name,g in (("off",0.),("strong",.78)):
        row,_ = sample(8,delta,name,g,t,None,(22,30,38))
        rows.append(row)
        if name=="off":
            thermal = np.exp(-np.arange(row["levels"])/t)
            require(np.max(abs(row["p_n"]-thermal/thermal.sum()))<1e-11,"oscillator")
        else:
            require(row["p0_over_max"]<.01,"strong coupling diagnostic")
    return dict(base=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,
                text=True).strip(),seed=None,python=platform.python_version(),
                numpy=np.__version__,scipy=scipy.__version__,blas_limit=1,
                hashes={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__).resolve(),)},J=J,omega=1,passed=True,
                nominal_g_T_phi=cases,
                scope="Finite periodic Gibbs trace. Fock convergence is diagnostic only.",
                phi="(a+a_dagger)/(2 sqrt(N))",phi_grid="nonnegative 0 through 2, step .005. Full density is even.",
                density_floor_relative=1e-8,rows=rows,pairs=pairs,crossover=cross)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run()
    args.output.parent.mkdir(exist_ok=True,parents=True)
    with args.output.open("x",encoding="utf-8",newline="\n") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")
