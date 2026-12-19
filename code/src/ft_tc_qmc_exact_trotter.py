"""Exact finite-Trotter expectation on the L-site ring by space transfer matrix.

For a given Trotter slice number M, the 2D classical weight of
``ft_tc_qmc_cluster.py`` has partition function Z = Tr[T^L] with the
2^M x 2^M symmetric transfer matrix

    T[a,b] = sqrt(w(a)) exp(Ks sum_k s_k(a) s_k(b)) sqrt(w(b)),
    w(a)   = prod_k b_time(a_k, a_{k+1}) exp(Hf sum_k a_k),
    b_time = cosh(u) if equal else sinh(u),

so <sum sigma^x>_rot = (2/beta) d ln Z / dh (finite difference in h).
Used to validate the QMC at small M (M=8, 10, 12 for L=8) without sampling.

Usage: python code/src/ft_tc_qmc_exact_trotter.py --L 8 --Ms 8 10 12 --out out.json
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np


def lnZ_trotter(L, M, T, h, J=-0.2, Delta=0.2):
    beta = 1.0 / T
    dt = beta / M
    u = dt * h / 2.0
    Ks = dt * abs(J)
    Hf = -dt * Delta / 2.0
    dim = 1 << M
    st = np.arange(dim, dtype=np.int64)
    bits = ((st[:, None] >> np.arange(M)[None, :]) & 1).astype(np.int8)
    s = (1 - 2 * bits).astype(np.float64)
    same = (s == np.roll(s, -1, axis=1))
    lb = np.where(same, math.log(math.cosh(u)),
                  math.log(math.sinh(u)) if u > 0 else -np.inf)
    logw = lb.sum(axis=1) + Hf * s.sum(axis=1)
    sw = np.exp(0.5 * (logw - logw.max()))
    Tmat = np.empty((dim, dim), dtype=np.float64)
    for a0 in range(0, dim, 256):
        a1 = min(dim, a0 + 256)
        Tmat[a0:a1] = np.exp(Ks * (s[a0:a1] @ s.T))
    Tmat *= sw[:, None] * sw[None, :]
    ev = np.linalg.eigvalsh(Tmat)
    del Tmat
    return float(np.log(np.sum(ev ** L))) + L * float(logw.max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769009898784)
    ap.add_argument("--J", type=float, default=-0.2)
    ap.add_argument("--Delta", type=float, default=0.2)
    ap.add_argument("--Ms", type=int, nargs="+", default=[8, 10, 12])
    ap.add_argument("--dh", type=float, default=1e-5)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rows = []
    for M in a.Ms:
        t0 = time.time()
        lp = lnZ_trotter(a.L, M, a.T, a.h + a.dh, a.J, a.Delta)
        lm = lnZ_trotter(a.L, M, a.T, a.h - a.dh, a.J, a.Delta)
        m = (2.0 / (1.0 / a.T)) * (lp - lm) / (2.0 * a.dh)
        rows.append(dict(L=a.L, M=M, T=a.T, h=a.h, est=m,
                         elapsed_s=time.time() - t0))
        print("L=%d M=%d exact-Trotter <sum sx>_rot = %.6f (%.1f s)" % (
            a.L, M, m, time.time() - t0), flush=True)
    if a.out:
        Path(a.out).write_text(json.dumps(dict(args=vars(a), rows=rows), indent=2),
                               encoding="utf-8")


if __name__ == "__main__":
    main()
