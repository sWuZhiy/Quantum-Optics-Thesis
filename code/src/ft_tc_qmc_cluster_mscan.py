"""Trotter-slice M convergence scan for the cluster QMC (C backend)."""
import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ft_tc_qmc_cluster_c as qc  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--Ms", type=int, nargs="+", default=[16, 32, 48, 64, 96])
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769009898784)
    ap.add_argument("--nprocs", type=int, default=16)
    ap.add_argument("--samples-per-proc", type=int, default=5000000)
    ap.add_argument("--seed-base", type=int, default=700)
    ap.add_argument("--out", default="m_scan.json")
    a = ap.parse_args()
    out = []
    for M in a.Ms:
        t0 = time.time()
        r = qc.run_multi_c(L=a.L, M=M, T=a.T, h=a.h, nprocs=a.nprocs,
                           samples_per_proc=a.samples_per_proc,
                           seed_base=a.seed_base + M, nblocks=100)
        e = r["estimator"]
        rec = dict(L=a.L, M=M, T=a.T, h=a.h,
                   total_samples=r["parameters"]["total_samples"],
                   est=e["est_mean"], est_sem=e["est_sem"],
                   est_rb=e["est_rb_mean"], est_rb_sem=e["est_rb_sem"],
                   N_mean=e["N_mean"], tau=e["N_tau_mean"],
                   wall_s=time.time() - t0)
        out.append(rec)
        print("M=%d  est=%.5f+-%.5f  RB=%.5f+-%.5f  wall=%.0fs" % (
            M, rec["est"], rec["est_sem"], rec["est_rb"], rec["est_rb_sem"],
            rec["wall_s"]), flush=True)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump({"settings": vars(a), "scan": out}, f, indent=2)


if __name__ == "__main__":
    main()
