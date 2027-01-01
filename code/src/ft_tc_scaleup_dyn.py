"""Gaussian nonzero Matsubara modes at fixed cavity centroid.

Periodic spin rings supply the *intensive* connected dynamical response.
Their length L is independent of the size N in the outer centroid integral.
This is a large-N fluctuation correction, not the exact finite-N pressure.
"""
import argparse
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import zeta

from ft_tc_deep_light12 import standing_sectors
from ft_tc_global_report import ROOT, write
from ft_tc_open_trace import demand
from ft_tc_scale_field import provenance
from ft_tc_upper_join import verified

STRONG = ROOT/"results"/"runs"/"2027-01-01-ft-tc-strong"
NAMES = ("logZ", "E", "n")
J = -.2
SOURCES = ("scaleup_dyn", "deep_light12", "deep_light", "low_photon",
           "global_report", "scale_field", "upper_join", "open_trace")


def ring_states(length, delta, h, exchange=J):
    """Eigenvalues and upper triangle of |<a|sum sigma_x/2|b>|^2."""
    blocks = []
    for mult, pieces, x in standing_sectors(length):
        diag = np.concatenate([exchange*b.diagonal()+delta*s.diagonal()/2 for b,s in pieces])
        dim = len(diag)
        op = np.zeros((dim, dim))
        k = x.shape[0]
        op[:k, k:] = .5*x
        op[k:, :k] = .5*x.T
        rows, cols = np.triu_indices(dim, 1)
        if h == 0:
            order = diag.argsort()
            energy = diag[order]
            upper = op[order[rows], order[cols]]
        else:
            energy, vectors = eigh(np.diag(diag)+h*op, driver="evr")
            upper = (vectors.T@(op@vectors))[rows, cols]
        blocks.append((mult, energy, rows, cols, upper**2))
    demand(sum(m*len(e) for m,e,*_ in blocks) == (1 << length), "state count")
    return blocks


def spectral_table(blocks, length, beta):
    """Return squared gaps, positive Lehmann residues and beta derivatives."""
    minimum = min(e[0] for _,e,*_ in blocks)
    energies = [e-minimum for _,e,*_ in blocks]
    boltz = [np.exp(-beta*e) for e in energies]
    z = sum(row[0]*p.sum() for row,p in zip(blocks,boltz,strict=True))
    mean = sum(row[0]*(p@e) for row,p,e in zip(blocks,boltz,energies,strict=True))/z
    terms = []
    for (mult,_,i,j,v),p,e in zip(blocks,boltz,energies,strict=True):
        gap = e[j]-e[i]
        factor = (2*mult/(length*z))*gap*v
        dp = (mean-e)*p
        terms.append((gap**2, factor*(p[i]-p[j]), factor*(dp[i]-dp[j])))
    gap2, weight, dw = np.concatenate(terms, axis=1)
    demand(np.all(weight >= 0), "nonpositive spectral measure")
    return gap2,weight,dw


def zero_field_table(delta, beta, exchange=J):
    """Infinite-chain zero-field formula from the 2 by 2 transfer matrix."""
    spin = np.array([-1., 1.])
    bond = exchange*np.outer(spin,spin)+delta*(spin[:,None]+spin[None,:])/4
    k = np.exp(-beta*bond)
    dk = -bond*k
    lam, vectors = eigh(k)
    v = vectors[:,1]
    dv = vectors[:,0]*(vectors[:,0]@dk@v)/(lam[1]-lam[0])
    triples = []
    for i in range(2):
        for j in range(2):
            gap = abs(delta+2*exchange*(spin[i]+spin[j]))
            # One up-flip and its reverse for given neighbors. Use the
            # more populated central state to factor the difference.
            mid = 0 if delta+2*exchange*(spin[i]+spin[j]) >= 0 else 1
            prob = v[i]*v[j]*k[i,mid]*k[mid,j]/lam[1]**2
            prob_b = prob*(dv[i]/v[i]+dv[j]/v[j]-bond[i,mid]-bond[mid,j]
                           -2*(v@dk@v)/lam[1])
            factor = -.5*gap*math.expm1(-beta*gap)
            triples.append((gap**2,prob*factor,prob_b*factor+.5*prob*gap**2*math.exp(-beta*gap)))
    return np.array(triples).T


def mode(table,beta,g,omega,m):
    """t, d_beta t, d_omega t for the normalized mode 1-t at m>0."""
    if m < 1:
        raise ValueError("static fluctuations belong to the centroid")
    d2,w,dw = table
    q = (2*np.pi*m/beta)**2
    y = 1/(d2+q)
    factor = 8*g*g*omega/(omega**2+q)
    chi = w@y
    t = factor*chi
    dt = factor*((dw@y)+2*q/beta*((w@(y*y))+chi/(omega**2+q)))
    return t,dt,t*(1/omega-2*omega/(omega**2+q))


def high_modes(table,beta,g,omega,first,order=10):
    """Sum the high-frequency polynomial and its derivatives with zeta.

    z=(first/m)^2. Expand t(z) and -log(1-t(z)) through z^order.
    The frequency and beta derivatives are taken at fixed physical field.
    """
    d2,w,dw = table
    q = (2*np.pi*first/beta)**2
    demand(max(float(np.max(d2)),omega**2) < q/2 and order >= 2,
           "tail expansion requires more explicit frequencies")
    t,dt,do,inv = np.zeros((4,order+1))
    inv[0] = 1.
    a = 8*omega*g*g/q**2
    b = -omega**2/q
    power = np.ones_like(w)
    for j in range(2,order+1):
        t[j] = a*(power@w)+b*t[j-1]
        dt[j] = a*(power@dw)+b*dt[j-1]  # population contribution
        do[j] = t[j]/omega-2*omega*t[j-1]/q+b*(do[j-1]-t[j-1]/omega)
        inv[j] = t[2:j+1]@inv[j-2::-1]  # 1/(1-t)
        power *= -d2/q
    j = np.arange(order+1)
    dt += 2*j*t/beta
    # z d/dz[-log(1-t)] = z t'(z)/(1-t)
    coeff = np.array([np.convolve(y,inv)[2:order+1] for y in (j*t,dt,do)])
    coeff[0] /= j[2:]
    return coeff@(zeta(2*j[2:],first)*float(first)**(2*j[2:]))


def determinant(table,beta,g,omega=1.,explicit=24,order=10):
    """Correction to log Z, internal energy, photon number and gap 1-t1."""
    if beta<=0 or omega<=0 or explicit<1:
        raise ValueError("invalid oscillator or temperature")
    t,dt,do = np.array([mode(table,beta,g,omega,m) for m in range(1,explicit+1)]).T
    demand(t[0]<1 and np.all(np.diff(t)<=0), "unstable nonzero frequency")
    val = np.array([-np.log1p(-t).sum(),(dt/(1-t)).sum(),(do/(1-t)).sum()])
    val += high_modes(table,beta,g,omega,explicit+1,order)
    return val*np.array([1.,-1.,-1/beta]),1-t[0]


LENGTHS = (6,8,10,12)
DEGREE = 6
EXPLICIT = 24
ORDER = 10
BETA_STEP = .001
G_STEP = 1.e-5


def unpack(vec):
    return {k:float(x) for k,x in zip(NAMES,vec,strict=True)}


def sample(length,delta,beta,g,h,full):
    blocks = ring_states(length,delta,h)
    table = spectral_table(blocks,length,beta)
    values,gap = determinant(table,beta,g,explicit=EXPLICIT,order=ORDER)
    d2,w,_ = table
    chi = [w@(1/(d2+(2*np.pi*m/beta)**2)) for m in (1,2,3)]
    out = dict(values=unpack(values),gap=float(gap),chi=list(map(float,chi)))
    if not full:
        return out
    ref,_ = determinant(table,beta,g,explicit=2*EXPLICIT,order=ORDER+2)
    out["tail_drift"] = unpack(abs(values-ref))
    plus = determinant(spectral_table(blocks,length,beta+BETA_STEP),beta+BETA_STEP,g)[0]
    minus = determinant(spectral_table(blocks,length,beta-BETA_STEP),beta-BETA_STEP,g)[0]
    beta_grad = (plus-minus)/(2*BETA_STEP)
    out["E_derivative_check"] = abs(float(beta_grad[0]+values[1]))
    beta_grad[0] = -values[1]
    out["grad_beta"] = unpack(beta_grad)
    grad = (determinant(table,beta,g+G_STEP)[0]-determinant(table,beta,g-G_STEP)[0])/(2*G_STEP)
    out["grad_g"] = unpack(grad)
    return out


def grid_fit(nodes, data, column):
    """Return ascending powers including the constant term."""
    return {k:np.polynomial.Polynomial.fit(nodes,[a[column][k] for a in data],
                                           DEGREE).convert().coef.tolist() for k in NAMES}


def evaluate(fit,u):
    return np.array([np.polynomial.polynomial.polyval(u,fit[k]) for k in NAMES])


def solve_case(delta,tag,station):
    def mid(k):
        return sum(map(float,station[k]))*.5
    t,g,x = map(mid,("T","g","x"))
    beta = 1/t
    nodes = 1.5*(1-np.cos(np.pi*np.arange(2*DEGREE+1)/(2*DEGREE)))
    all_u = nodes.tolist()+[1.]
    history = []
    previous = None
    exact = determinant(zero_field_table(float(delta),beta),beta,g)[0]
    for length in LENGTHS:
        points = [sample(length,float(delta),beta,g,math.sqrt(x*u),
                         length==LENGTHS[-1] and i<=2*DEGREE and i%2==0)
                  for i,u in enumerate(all_u)]
        values = np.array([list(a["values"].values()) for a in points])
        checks = dict(L=length,zero_drift=unpack(abs(values[0]-exact)),
                      at_coexistence=unpack(values[-1]),contrast=unpack(values[-1]-values[0]),
                      min_gap=min(a["gap"] for a in points))
        if previous is not None:
            checks["drift"] = unpack(abs(values-previous).max(axis=0))
            checks["contrast_drift"] = unpack(abs(values[-1]-values[0]-previous[-1]+previous[0]))
        history.append(checks)
        previous = values
    train, holdout = nodes[::2], all_u[1:2*DEGREE:2]+[1.]
    records = points[:2*DEGREE+1:2]
    fit = grid_fit(train,records,"values")
    fit_beta = grid_fit(train,records,"grad_beta")
    fit_g = grid_fit(train,records,"grad_g")
    differences = [abs(evaluate(fit,u)-v) for u,v in
                   zip(holdout, np.vstack((values[1:2*DEGREE:2],values[-1])),strict=True)]
    err = np.max(differences,axis=0)
    tail = np.max([list(row["tail_drift"].values()) for row in records],axis=0)
    largest = max(row["E_derivative_check"] for row in records)
    demand(history[-1]["min_gap"] > .4 and np.max(err) < 1.e-10 and np.max(tail)<1.e-11
           and max(history[-1]["drift"].values()) < 1.e-9 and largest < 1.e-7,
           "dynamical consistency")
    shift = float(values[-1,0]-values[0,0])
    print(delta,tag,"log ratio",shift,"length",max(history[-1]["drift"].values()),
          "fit",max(err),"tail",max(tail),flush=True)
    return dict(T=t,g=g,x_ref=x,fit=fit,fit_beta=fit_beta,fit_g=fit_g,
                history=history,u=all_u,points=points,holdout=holdout,fit_drift=unpack(err),
                tail_drift=unpack(tail),E_derivative_check=largest,exact_zero=unpack(exact),
                log_weight_shift=shift,weight_factor=math.exp(shift))


def run(folder=STRONG):
    files = [folder/"peaks9.json",folder/"peaks10.json"]
    older,newer = map(verified,files)
    selected = {a["delta"]:a for a in older["cases"]+newer["cases"]}
    cases = {}
    for delta in ("0.3985","0.3995"):
        cases[delta] = {label:solve_case(delta,label,selected[delta]["stations"][label])
                        for label in ("joint","P","Q")}
    return dict(**provenance(SOURCES,files),numpy=np.__version__,scipy=scipy.__version__,
                lengths=LENGTHS,explicit=EXPLICIT,order=ORDER,degree=DEGREE,domain_u=[0.,3.],
                beta_step=BETA_STEP,g_step=G_STEP,cases=cases,passed=True,
                scope="Nonzero Gaussian modes, fixed physical h. Coefficients ascending in "
                      "u=h^2/x_ref. E and n are extensive corrections in total, not per site. "
                      "Temperature slopes differentiate beta at fixed h,g. Not an N error bound.")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input",type=Path,default=STRONG)
    cli.add_argument("--output",type=Path,required=True)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    write(args.output,run(args.input.resolve()))
