"""Validation campaign for the cluster QMC (C backend) against exact diagonalisation.

Runs:
  * ED checks at (L, M=16, T, h) for L=4, 8, 10 (dense ED for the same rotated
    Hamiltonian H~ = J sum zz + (Delta/2) sum z - (h/2) sum x, PBC);
  * M-convergence scan at L=4 (ED exact) for the Trotter slice number.

Usage:
  python code/src/ft_tc_qmc_cluster_validate.py --out validate.json [--quick]
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ft_tc_qmc_cluster_c as qc  # noqa: E402


def ed_sum_sigma_x(L, T, h, J=-0.2, Delta=0.2):
    """Dense ED for <sum sigma^x>_rot on the periodic chain (L <= 10)."""
    dim = 1 << L
    states = np.arange(dim)
    s = np.empty((dim, L), dtype=np.float64)
    for i in range(L):
        s[:, i] = 1.0 - 2.0 * ((states >> i) & 1)
    diag = (J * np.sum(s * np.roll(s, -1, axis=1), axis=1)
            + 0.5 * Delta * np.sum(s, axis=1))
    H = np.diag(diag.astype(np.float64))
    for i in range(L):
        H[states, states ^ (1 << i)] += -0.5 * h
    ev, V = np.linalg.eigh(H)
    beta = 1.0 / T
    w = np.exp(-beta * (ev - ev.min()))
    w /= w.sum()
    val = 0.0
    for a in range(dim):
        va = V[:, a]
        m = 0.0
        for i in range(L):
            m += float(np.dot(va, V[np.arange(dim) ^ (1 << i), a]))
        val += w[a] * m
    return float(val)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769009898784)
    ap.add_argument("--nprocs", type=int, default=16)
    ap.add_argument("--samples-per-proc", type=int, default=2000000)
    ap.add_argument("--seed-base", type=int, default=300)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="validate.json")
    a = ap.parse_args()
    npp = a.samples_per_proc // (10 if a.quick else 1)
    cases = [
        dict(name="L4_T1_h05", L=4, M=16, T=1.0, h=0.5, npp=npp),
        dict(name="L4_target", L=4, M=16, T=a.T, h=a.h, npp=npp),
        dict(name="L8_target", L=8, M=32, T=a.T, h=a.h, npp=npp),
        dict(name="L10_target", L=10, M=32, T=a.T, h=a.h, npp=npp),
    ]
    out = {"settings": vars(a), "ed_checks": [], "m_scan": [], "exact_2d": []}
    for k, c in enumerate(cases):
        t0 = time.time()
        r = qc.run_multi_c(L=c["L"], M=c["M"], T=c["T"], h=c["h"],
                           nprocs=a.nprocs, samples_per_proc=c["npp"],
                           seed_base=a.seed_base + 10 * k, nblocks=100)
        ed = ed_sum_sigma_x(c["L"], c["T"], c["h"])
        e = r["estimator"]
        out["ed_checks"].append(dict(
            name=c["name"], L=c["L"], M=c["M"], T=c["T"], h=c["h"],
            ed=ed, est=e["est_mean"], est_sem=e["est_sem"],
            est_rb=e["est_rb_mean"], est_rb_sem=e["est_rb_sem"],
            z_est=(e["est_mean"] - ed) / e["est_sem"],
            z_rb=(e["est_rb_mean"] - ed) / e["est_rb_sem"],
            total_samples=r["parameters"]["total_samples"],
            wall_s=time.time() - t0))
        print(c["name"], "est=%.5f+-%.5f RB=%.5f+-%.5f ED=%.5f (z=%.1f/%.1f)" % (
            e["est_mean"], e["est_sem"], e["est_rb_mean"], e["est_rb_sem"], ed,
            out["ed_checks"][-1]["z_est"], out["ed_checks"][-1]["z_rb"]))
    # exact enumeration check of the 2D Trotter weight at L=8, M=2 (2^16 configs)
    from ft_tc_qmc_cluster import model_params
    L2, M2 = 8, 2
    p2 = model_params(a.T, a.h, M=M2, L=L2)
    dim = 1 << (M2 * L2)
    st = np.arange(dim)
    bits = ((st[:, None] >> np.arange(M2 * L2)[None, :]) & 1).astype(np.int8)
    s = 1 - 2 * bits.reshape(dim, M2, L2)
    ee = (p2["Ks"] * np.sum(s * np.roll(s, -1, axis=2), axis=(1, 2))
          + p2["Kt"] * np.sum(s * np.roll(s, -1, axis=1), axis=(1, 2))
          + p2["Hf"] * np.sum(s, axis=(1, 2)))
    ee = ee - np.max(ee)
    w = np.exp(ee)
    w /= w.sum()
    Nex = np.sum(s != np.roll(s, -1, axis=1), axis=(1, 2)).astype(float)
    est_ex = L2 * p2["tanh_u"] + Nex * (p2["coth_u"] - p2["tanh_u"]) / M2
    ex2 = dict(exact_N=float(np.dot(w, Nex)), exact_est=float(np.dot(w, est_ex)))
    r2 = qc.run_multi_c(L=L2, M=M2, T=a.T, h=a.h, nprocs=a.nprocs,
                        samples_per_proc=npp, seed_base=a.seed_base + 50,
                        nblocks=100)
    e2 = r2["estimator"]
    ex2.update(est=e2["est_mean"], est_sem=e2["est_sem"],
               est_rb=e2["est_rb_mean"], est_rb_sem=e2["est_rb_sem"],
               N_mean=e2["N_mean"],
               z_rb=(e2["est_rb_mean"] - ex2["exact_est"]) / e2["est_rb_sem"])
    out["exact_2d"].append(ex2)
    print("exact_2d L=8,M=2: exact est=%.5f  QMC est_RB=%.5f+-%.5f (z=%.1f)" % (
        ex2["exact_est"], ex2["est_rb"], ex2["est_rb_sem"], ex2["z_rb"]))
    # M scan at L=4 (exact ED reference)
    ed4 = ed_sum_sigma_x(4, a.T, a.h)
    mlist = [8, 16, 32, 64] if not a.quick else [8, 16]
    for j, M in enumerate(mlist):
        t0 = time.time()
        r = qc.run_multi_c(L=4, M=M, T=a.T, h=a.h, nprocs=a.nprocs,
                           samples_per_proc=npp, seed_base=a.seed_base + 100 + j,
                           nblocks=100)
        e = r["estimator"]
        out["m_scan"].append(dict(M=M, ed=ed4, est=e["est_mean"], est_sem=e["est_sem"],
                                  est_rb=e["est_rb_mean"], est_rb_sem=e["est_rb_sem"],
                                  wall_s=time.time() - t0))
        print("M=%d est_RB=%.5f+-%.5f (ED %.5f)" % (
            M, e["est_rb_mean"], e["est_rb_sem"], ed4))
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
