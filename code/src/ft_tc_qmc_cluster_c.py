"""ctypes wrapper + multiprocess runner for the C Swendsen-Wang cluster QMC.

Numerics live in ``ft_tc_qmc_cluster.c`` (compiled to ``ft_tc_qmc_cluster_c.dll``
next to this file, or at $FT_TC_QMC_CLUSTER_DLL).  Same model / estimators as
``ft_tc_qmc_cluster.py`` (the pure-numpy reference implementation):

  est_N  = L tanh u + N (coth u - tanh u)/M
  est_RB = L tanh u + RB (coth u - tanh u)/M,  RB = 0.5 * (# inactive temporal
           FK bonds whose endpoint clusters differ)   [Rao-Blackwellised N]

Error bars: block means (blocking, nblocks blocks per chain); chains are
independent seeds combined by inverse-variance weighting.
"""
import argparse
import ctypes
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from ft_tc_qmc_cluster import model_params

_DLL = None


def _load_dll():
    global _DLL
    if _DLL is None:
        path = os.environ.get("FT_TC_QMC_CLUSTER_DLL") or os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "ft_tc_qmc_cluster_c.dll")
        if not os.path.exists(path):
            raise FileNotFoundError(
                "missing %s; build with: gcc -O3 -shared -o %s code/src/ft_tc_qmc_cluster.c"
                % (path, path))
        lib = ctypes.CDLL(path)
        dp = ctypes.POINTER(ctypes.c_double)
        lib.run_chain_c.argtypes = [
            ctypes.c_int, ctypes.c_int, ctypes.c_longlong, ctypes.c_int,
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int,
            ctypes.c_uint64, ctypes.c_int, ctypes.c_int, dp, dp, dp]
        lib.run_chain_c.restype = ctypes.c_int
        _DLL = lib
    return _DLL


def run_chain_c(L, M, beta, h, J=-0.2, Delta=0.2, samples=100000, thermal=40,
                seed=0, want_rb=True, nblocks=100):
    """Run one C chain; returns stats dict (blocking sem for the estimators)."""
    T = 1.0 / beta
    p = model_params(T, h, J=J, Delta=Delta, M=M, L=L)
    lib = _load_dll()
    nblocks = max(2, min(int(nblocks), int(samples) // 10))
    block_N = np.zeros(nblocks, dtype=np.float64)
    block_RB = np.zeros(nblocks, dtype=np.float64)
    stats = np.zeros(5, dtype=np.float64)
    dp = ctypes.POINTER(ctypes.c_double)
    rc = lib.run_chain_c(
        int(L), int(M), int(samples), int(thermal),
        float(p["pt_break"]), float(p["ps_break"]), float(p["ph"]),
        int(p["ghost_spin"]), ctypes.c_uint64(int(seed)), 1 if want_rb else 0,
        int(nblocks),
        block_N.ctypes.data_as(dp), block_RB.ctypes.data_as(dp), stats.ctypes.data_as(dp))
    if rc != 0:
        raise RuntimeError("run_chain_c failed with rc=%d" % rc)
    total = float(stats[4])
    per = total / nblocks
    mN = block_N / per
    mRB = block_RB / per
    meanN = float(mN.mean())
    semN = float(mN.std(ddof=1) / math.sqrt(nblocks))
    meanRB = float(mRB.mean())
    semRB = float(mRB.std(ddof=1) / math.sqrt(nblocks))
    varN = float(stats[1] / total - meanN * meanN)
    iid_semN = math.sqrt(max(varN, 0.0) / total)
    tau_N = (semN / iid_semN) ** 2 if iid_semN > 0 else 1.0
    scale = (p["coth_u"] - p["tanh_u"]) / M
    base = L * p["tanh_u"]
    est_mean = base + meanN * scale
    est_sem = semN * scale
    est_rb_mean = base + meanRB * scale
    est_rb_sem = semRB * scale
    return dict(
        seed=int(seed), samples=int(total), nblocks=int(nblocks),
        est_mean=est_mean, est_sem=est_sem,
        est_rb_mean=est_rb_mean, est_rb_sem=est_rb_sem,
        N_mean=meanN, N_sem=semN, N_var=varN, N_tau=tau_N,
        rb_mean=meanRB, rb_sem=semRB,
        base=base, scale=scale,
    )


def _chain_task(kw):
    return run_chain_c(**kw)


def combine(chains, params, wall):
    """Inverse-variance combination over independent chains (blocking sems)."""
    def wmean(means, sems):
        w = 1.0 / np.maximum(np.asarray(sems, float), 1e-300) ** 2
        m = float(np.sum(w * np.asarray(means)) / np.sum(w))
        s = float(1.0 / math.sqrt(np.sum(w)))
        chi2 = float(np.sum(w * (np.asarray(means) - m) ** 2))
        return m, s, chi2

    mN, sN, chi2N = wmean([c["est_mean"] for c in chains],
                          [c["est_sem"] for c in chains])
    mRB, sRB, chi2RB = wmean([c["est_rb_mean"] for c in chains],
                             [c["est_rb_sem"] for c in chains])
    L = params["L"]
    return dict(
        parameters=params,
        estimator=dict(
            est_mean=mN, est_sem=sN, est_per_site=mN / L, est_sem_per_site=sN / L,
            est_rb_mean=mRB, est_rb_sem=sRB, est_rb_per_site=mRB / L,
            est_rb_sem_per_site=sRB / L,
            chi2_across_chains_N=chi2N, chi2_across_chains_RB=chi2RB,
            dof=max(len(chains) - 1, 1),
            N_mean=float(np.mean([c["N_mean"] for c in chains])),
            N_tau_mean=float(np.mean([c["N_tau"] for c in chains])),
        ),
        chains=chains,
        timing=dict(wall_s=wall,
                    samples_per_s=params["total_samples"] / max(wall, 1e-9)),
    )


def run_multi_c(L, M, T, h, J=-0.2, Delta=0.2, nprocs=8,
                samples_per_proc=200000, thermal=40, seed_base=0,
                want_rb=True, nblocks=100):
    beta = 1.0 / T
    tasks = [
        dict(L=L, M=M, beta=beta, h=h, J=J, Delta=Delta, samples=samples_per_proc,
             thermal=thermal, seed=seed_base * 1000003 + rank,
             want_rb=want_rb, nblocks=nblocks)
        for rank in range(nprocs)
    ]
    t0 = time.time()
    if nprocs > 1:
        with ProcessPoolExecutor(max_workers=nprocs) as ex:
            chains = list(ex.map(_chain_task, tasks))
    else:
        chains = [_chain_task(tasks[0])]
    wall = time.time() - t0
    params = dict(L=L, M=M, T=T, h=h, J=J, Delta=Delta, nprocs=nprocs,
                  samples_per_proc=samples_per_proc,
                  total_samples=nprocs * samples_per_proc,
                  thermal=thermal, seed_base=seed_base)
    return combine(chains, params, wall)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--M", type=int, default=16)
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769)
    ap.add_argument("--J", type=float, default=-0.2)
    ap.add_argument("--Delta", type=float, default=0.2)
    ap.add_argument("--nprocs", type=int, default=8)
    ap.add_argument("--samples-per-proc", type=int, default=200000)
    ap.add_argument("--thermal", type=int, default=40)
    ap.add_argument("--seed-base", type=int, default=0)
    ap.add_argument("--nblocks", type=int, default=100)
    ap.add_argument("--no-rb", action="store_true")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    res = run_multi_c(a.L, a.M, a.T, a.h, J=a.J, Delta=a.Delta,
                      nprocs=a.nprocs, samples_per_proc=a.samples_per_proc,
                      thermal=a.thermal, seed_base=a.seed_base,
                      want_rb=not a.no_rb, nblocks=a.nblocks)
    print(json.dumps(res["estimator"], indent=2))
    print("wall %.1f s, %.0f samples/s" % (res["timing"]["wall_s"],
                                          res["timing"]["samples_per_s"]))
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
