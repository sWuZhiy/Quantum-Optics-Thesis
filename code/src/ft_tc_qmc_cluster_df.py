"""Thermodynamic-integration free energy difference at the target point from cluster QMC.

Reads df_M32_k{k}.json and df_M16_k{k}.json (k=1..8, h_k = k h*/8) from --run-dir.
Per node: Trotter extrapolation a_k = (4 b32 - b16)/3 (1/M^2), sem_k = sqrt(16 s32^2 + s16^2)/3.
Then
    df = f(h*) - f(0) = -(1/2) * int_0^{h*} <sum sigma^x>_rot(h) dh
via composite Simpson (n=8) and (from the k=2,4,6,8 subset) n=4 as a quadrature check.
Reports total and per-site values and compares with the transfer-matrix value.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

HSTAR_DEFAULT = 0.036075769009898784
DF_TRANSFER_PER_SITE_DEFAULT = -0.00034042636234187207  # main-window transfer, Delta=.2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default="results/runs/2026-12-19-ft-tc-qmc-cluster")
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--hstar", type=float, default=HSTAR_DEFAULT)
    ap.add_argument("--prefix", default="df")
    ap.add_argument("--transfer-per-site", type=float, default=DF_TRANSFER_PER_SITE_DEFAULT)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rd = Path(a.run_dir)
    HSTAR = a.hstar
    DF_TRANSFER_PER_SITE = a.transfer_per_site
    DF_TRANSFER_TOTAL = DF_TRANSFER_PER_SITE * a.L
    rows = []
    for k in range(1, 9):
        f32 = rd / f"{a.prefix}_M32_k{k}.json"
        f16 = rd / f"{a.prefix}_M16_k{k}.json"
        if not (f32.exists() and f16.exists()):
            raise FileNotFoundError(f"missing df node files for k={k}")
        e32 = json.load(open(f32))["estimator"]
        e16 = json.load(open(f16))["estimator"]
        b32, s32 = e32["est_rb_mean"], e32["est_rb_sem"]
        b16, s16 = e16["est_rb_mean"], e16["est_rb_sem"]
        ext = (4.0 * b32 - b16) / 3.0
        ext_sem = math.sqrt(16.0 * s32 ** 2 + s16 ** 2) / 3.0
        rows.append(dict(k=k, h=HSTAR * k / 8.0,
                         est_M32=b32, sem_M32=s32, est_M16=b16, sem_M16=s16,
                         extrapolated=ext, sem_extrapolated=ext_sem))
    f = np.array([0.0] + [r["extrapolated"] for r in rows])
    s = np.array([0.0] + [r["sem_extrapolated"] for r in rows])
    f32a = np.array([0.0] + [r["est_M32"] for r in rows])
    s32a = np.array([0.0] + [r["sem_M32"] for r in rows])

    def simpson(vals, sems, idx, n):
        h = HSTAR / n
        w = np.array([1 if i in (0, n) else (4 if i % 2 == 1 else 2) for i in range(n + 1)])
        v = np.array([vals[i] for i in idx])
        se = np.array([sems[i] for i in idx])
        integral = (h / 3.0) * float(np.dot(w, v))
        err = (h / 3.0) * math.sqrt(float(np.sum((w * se) ** 2)))
        return -0.5 * integral, 0.5 * err

    out = dict(hstar=HSTAR, L=a.L, nodes=rows)
    # n=8 using all nodes 0..8 (extrapolated)
    df8, e8 = simpson(f, s, list(range(9)), 8)
    out["df_n8_extrapolated"] = dict(total=df8, sem_total=e8,
                                     per_site=df8 / a.L, sem_per_site=e8 / a.L)
    # n=4 using nodes 0,2,4,6,8 (extrapolated)
    df4, e4 = simpson(f, s, [0, 2, 4, 6, 8], 4)
    out["df_n4_extrapolated"] = dict(total=df4, sem_total=e4,
                                     per_site=df4 / a.L, sem_per_site=e4 / a.L)
    # raw M=32 (no Trotter extrapolation), n=8
    df32, e32 = simpson(f32a, s32a, list(range(9)), 8)
    out["df_n8_M32_raw"] = dict(total=df32, sem_total=e32,
                                per_site=df32 / a.L, sem_per_site=e32 / a.L)
    out["transfer"] = dict(per_site=DF_TRANSFER_PER_SITE, total=DF_TRANSFER_TOTAL)
    best = out["df_n8_extrapolated"]
    out["z_vs_transfer"] = (best["total"] - DF_TRANSFER_TOTAL) / best["sem_total"]
    txt = json.dumps(out, indent=2)
    print(txt)
    if a.out:
        open(a.out, "w", encoding="utf-8").write(txt + "\n")


if __name__ == "__main__":
    main()
