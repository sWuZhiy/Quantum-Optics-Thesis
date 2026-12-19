"""Swendsen-Wang cluster QMC for the Suzuki-Trotter worldline of the mixed-field Ising chain.

Model (rotated basis, all weights positive after the ghost-spin trick):

    H~ = J sum_i sigma^z_i sigma^z_{i+1} + (Delta/2) sum_i sigma^z_i - (h/2) sum_i sigma^x_i

on a ring of L sites (J=-0.2, Delta=0.2, h>0).  Trotter-Suzuki: M imaginary-time
slices, dt = beta/M, u = dt*h/2.  The discrete path-integral weight is the 2D
classical Ising weight on an M x L torus,

    W(s) = exp(Ks sum_space s s' + Kt sum_time s s' + Hf sum s),
    Ks = dt |J|,  Kt = 1/2 ln coth(u),  Hf = -dt Delta/2.

The longitudinal field Hf is represented by a ghost spin fixed to sign(Hf)
(standard ghost-spin Swendsen-Wang).  One sweep builds the FK bonds (temporal
bonds are almost always active: P(break) = tanh u; spatial active w.p.
1-exp(-2 Ks); ghost bond active if s==ghost_spin w.p. 1-exp(-2|Hf|)), finds
clusters by a per-column temporal *segment* labelling plus a union-find over
segments, and flips every non-ghost cluster with probability 1/2.

Estimators of <sum_i sigma^x_i>_rot (positive in this basis):

    est_N  = L tanh u + N (coth u - tanh u)/M,
             N = number of temporal spin kinks (s_{k,i} != s_{k+1,i});
    est_RB = L tanh u + (RB/2)(coth u - tanh u)/M,
             RB = number of *inactive* temporal FK bonds whose endpoint
                  clusters are different (Rao-Blackwellised: E[N | FK bonds]).

Both are unbiased estimators of `<sum_i sigma^x_i>_rot` for the Trotter-Suzuki
ensemble at given (L, M, T, h).
"""
import argparse
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np


def model_params(T, h, J=-0.2, Delta=0.2, M=16, L=8):
    """Derived Trotter-Suzuki and cluster parameters."""
    beta = 1.0 / T
    dt = beta / M
    u = dt * h / 2.0
    Ks = dt * abs(J)
    Kt = 0.5 * math.log(1.0 / math.tanh(u)) if u > 0 else 0.0
    Hf = -dt * Delta / 2.0
    return dict(
        T=T, beta=beta, dt=dt, u=u, Ks=Ks, Kt=Kt, Hf=Hf,
        tanh_u=math.tanh(u), coth_u=(1.0 / math.tanh(u) if u > 0 else math.inf),
        pt_break=math.tanh(u),                 # 1 - (1 - exp(-2 Kt))
        ps_break=math.exp(-2.0 * Ks),          # 1 - (1 - exp(-2 Ks))
        ph=1.0 - math.exp(-2.0 * abs(Hf)),
        ghost_spin=(-1 if Hf < 0 else 1),
    )


def sweep(s, rng, p, want_rb=False):
    """One Swendsen-Wang cluster sweep on the M x L torus.

    s : int8 array (M, L), values +-1 (modified copy returned).
    Returns (s_new, rb_count) where rb_count = number of inactive temporal
    bonds whose endpoints lie in different clusters (0 if not want_rb).
    """
    M, L = s.shape
    # temporal bonds (k,i)-(k+1,i): break if spins differ or random break
    br_t = (s != np.roll(s, -1, axis=0)) | (rng.random((M, L)) < p["pt_break"])
    # linear segment label per column = exclusive cumsum of breaks along time
    lab = np.zeros((M, L), dtype=np.int64)
    np.cumsum(br_t[:-1], axis=0, out=lab[1:])
    mx = lab.max(axis=0)
    wrap_ok = ~br_t[-1]                          # wrap bond (M-1 -> 0) active
    if wrap_ok.any():
        # active wrap bond merges the first and last linear segments
        mm = wrap_ok[None, :] & (mx[None, :] > 0) & (lab == mx[None, :])
        lab[mm] = 0
    seg_count = np.where(wrap_ok, np.maximum(mx, 1), mx + 1)
    off = np.concatenate(([0], np.cumsum(seg_count)[:-1]))
    segid = lab + off[None, :]
    S = int(off[-1] + seg_count[-1])             # number of segments (<= M*L)

    parent = list(range(S + 1))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # spatial bonds (k,i)-(k,i+1)
    act_s = (s == np.roll(s, -1, axis=1)) & (rng.random((M, L)) >= p["ps_break"])
    ks, is_ = np.nonzero(act_s)
    for k, i in zip(ks.tolist(), is_.tolist()):
        u = int(segid[k, i])
        v = int(segid[k, i + 1 if i + 1 < L else 0])
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[rv] = ru
    # ghost bonds
    gb = (s == p["ghost_spin"]) & (rng.random((M, L)) < p["ph"])
    if gb.any():
        gk, gi = np.nonzero(gb)
        for k, i in zip(gk.tolist(), gi.tolist()):
            r = find(int(segid[k, i]))
            rg = find(S)
            if r != rg:
                parent[r] = rg
    root_ghost = find(S)
    roots = np.array([find(j) for j in range(S)], dtype=np.int64)
    rb_count = 0
    if want_rb:
        root_spin = roots[segid]
        rb_count = int(np.sum(br_t & (root_spin != np.roll(root_spin, -1, axis=0))))
    coin = rng.random(S + 1) < 0.5
    flip_seg = coin[roots] & (roots != root_ghost)
    s = np.where(flip_seg[segid], -s, s).astype(np.int8)
    return s, rb_count


def blocking_sem(x, n_blocks=(8, 16, 32)):
    """Blocking (batch-means) standard error for a correlated series."""
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    out = {}
    for nb in n_blocks:
        if nb > n // 4:
            continue
        b = n // nb
        means = x[:b * nb].reshape(nb, b).mean(axis=1)
        out[int(b)] = float(means.std(ddof=1) / math.sqrt(nb))
    return out


def run_chain(L, M, beta, h, J=-0.2, Delta=0.2, samples=20000, thermal=40,
              seed=0, want_rb=True, thin=1):
    """Single Markov chain; returns dict with estimator means/sems."""
    T = 1.0 / beta
    p = model_params(T, h, J=J, Delta=Delta, M=M, L=L)
    rng = np.random.default_rng(seed)
    s = rng.choice(np.array([-1, 1], dtype=np.int8), size=(M, L))
    for _ in range(thermal):
        s, _ = sweep(s, rng, p)
    Ns = np.empty(samples, dtype=np.float64)
    RBs = np.empty(samples, dtype=np.float64)
    for it in range(samples):
        for _ in range(thin):
            s, rb = sweep(s, rng, p, want_rb=want_rb)
        Ns[it] = np.sum(s != np.roll(s, -1, axis=0))
        RBs[it] = 0.5 * rb
    scale = (p["coth_u"] - p["tanh_u"]) / M
    base = L * p["tanh_u"]
    est = base + Ns * scale
    est_rb = base + RBs * scale
    out = dict(
        seed=int(seed), samples=int(samples), thin=int(thin),
        est_mean=float(est.mean()),
        est_sem=float(est.std(ddof=1) / math.sqrt(samples)),
        est_rb_mean=float(est_rb.mean()),
        est_rb_sem=float(est_rb.std(ddof=1) / math.sqrt(samples)),
        N_mean=float(Ns.mean()), N_var=float(Ns.var()),
        rb_mean=float(RBs.mean()), rb_var=float(RBs.var()),
        base=float(base), scale=float(scale),
        blocking_est=blocking_sem(est),
        blocking_N=blocking_sem(Ns),
    )
    return out


def _worker_init():
    pass


def _chain_task(kw):
    return run_chain(**kw)


def run_multi(L, M, T, h, J=-0.2, Delta=0.2, nprocs=8, samples_per_proc=100000,
              thermal=40, seed_base=0, thin=1, want_rb=True):
    """Run nprocs independent chains in parallel and combine."""
    beta = 1.0 / T
    tasks = [
        dict(L=L, M=M, beta=beta, h=h, J=J, Delta=Delta,
             samples=samples_per_proc, thermal=thermal,
             seed=seed_base * 1000003 + rank, want_rb=want_rb, thin=thin)
        for rank in range(nprocs)
    ]
    t0 = time.time()
    if nprocs > 1:
        with ProcessPoolExecutor(max_workers=nprocs) as ex:
            chains = list(ex.map(_chain_task, tasks))
    else:
        chains = [_chain_task(tasks[0])]
    wall = time.time() - t0
    return combine_chains(chains, dict(L=L, M=M, T=T, h=h, J=J, Delta=Delta,
                                       nprocs=nprocs, samples_per_proc=samples_per_proc,
                                       total_samples=nprocs * samples_per_proc,
                                       thermal=thermal, seed_base=seed_base, thin=thin),
                          wall)


def combine_chains(chains, params, wall):
    """Inverse-variance combination over independent chains."""
    means = np.array([c["est_mean"] for c in chains])
    sems = np.array([c["est_sem"] for c in chains])
    w = 1.0 / np.maximum(sems, 1e-300) ** 2
    mean = float(np.sum(w * means) / np.sum(w))
    sem = float(1.0 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (means - mean) ** 2))
    rb_means = np.array([c["est_rb_mean"] for c in chains])
    rb_sems = np.array([c["est_rb_sem"] for c in chains])
    wr = 1.0 / np.maximum(rb_sems, 1e-300) ** 2
    rb_mean = float(np.sum(wr * rb_means) / np.sum(wr))
    rb_sem = float(1.0 / math.sqrt(np.sum(wr)))
    N_mean = float(np.mean([c["N_mean"] for c in chains]))
    return dict(
        parameters=params,
        estimator=dict(
            est_mean=mean, est_sem=sem,
            est_rb_mean=rb_mean, est_rb_sem=rb_sem,
            est_per_site=mean / params["L"], est_sem_per_site=sem / params["L"],
            est_rb_per_site=rb_mean / params["L"], est_rb_sem_per_site=rb_sem / params["L"],
            chi2_across_chains=chi2, dof=max(len(chains) - 1, 1),
            N_mean=N_mean, N_mean_per_site=N_mean / params["L"],
        ),
        chains=chains,
        timing=dict(wall_s=wall,
                    samples_per_s=params["total_samples"] / max(wall, 1e-9)),
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--M", type=int, default=16)
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769)
    ap.add_argument("--J", type=float, default=-0.2)
    ap.add_argument("--Delta", type=float, default=0.2)
    ap.add_argument("--nprocs", type=int, default=8)
    ap.add_argument("--samples-per-proc", type=int, default=100000)
    ap.add_argument("--thermal", type=int, default=40)
    ap.add_argument("--seed-base", type=int, default=0)
    ap.add_argument("--thin", type=int, default=1)
    ap.add_argument("--no-rb", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = run_multi(a.L, a.M, a.T, a.h, J=a.J, Delta=a.Delta,
                    nprocs=a.nprocs, samples_per_proc=a.samples_per_proc,
                    thermal=a.thermal, seed_base=a.seed_base, thin=a.thin,
                    want_rb=not a.no_rb)
    print(json.dumps(res["estimator"], indent=2))
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
