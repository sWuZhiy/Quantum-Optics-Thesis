"""Combine cluster-QMC runs and do the 1/M^2 Trotter extrapolation at the target point.

Reads (from a run directory):
  target_L8_M32.json, anchor_L8_M16.json, anchor_L8_M64.json,
  m_scan_L8.json, validate.json
Writes analysis JSON with
  * per-M weighted combination of the Rao-Blackwellised estimator est_RB,
  * weighted linear fit  est(M) = a + c/M^2  (and the M=32 raw comparison),
  * comparison with ED (L=8, L=10) and the transfer-matrix infinite-chain value.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ft_tc_qmc_cluster_validate import ed_sum_sigma_x  # noqa: E402

ED_L8 = 0.30194948108133696       # dense ED, <sum sigma^x>_rot, L=8, T=.2570, h*
ED_L10 = 0.37745369177059496
TRANSFER_PER_SITE = 0.0377460724  # transfer matrix infinite chain, 1/M^2 fit M=10..18


def wcombine(vals, sems):
    w = 1.0 / np.asarray(sems, dtype=float) ** 2
    m = float(np.sum(w * np.asarray(vals)) / np.sum(w))
    s = float(1.0 / math.sqrt(np.sum(w)))
    return m, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", default="results/runs/2026-12-19-ft-tc-qmc-cluster")
    ap.add_argument("--T", type=float, default=0.2570)
    ap.add_argument("--h", type=float, default=0.036075769009898784)
    ap.add_argument("--Delta", type=float, default=0.2)
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--ed-ref", type=float, default=None)
    ap.add_argument("--transfer-ref-total", type=float, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    rd = Path(a.run_dir)
    ED_L8 = a.ed_ref if a.ed_ref is not None else ed_sum_sigma_x(a.L, a.T, a.h, J=-0.2, Delta=a.Delta)
    TR_L8 = a.transfer_ref_total if a.transfer_ref_total is not None else 8 * TRANSFER_PER_SITE
    per_M = {}

    def add(M, val, sem, source):
        per_M.setdefault(int(M), []).append((float(val), float(sem), source))

    for p in sorted(rd.glob("*.json")):
        if p.name in ("validate.json", "m_scan_L8.json", "analysis.json",
                      "exact_2d_L8_M2.json"):
            continue
        if p.name.startswith("df_"):
            continue
        try:
            d = json.load(open(p))
        except Exception:
            continue
        if not (isinstance(d, dict) and "parameters" in d and "estimator" in d):
            continue
        par = d["parameters"]
        e = d["estimator"]
        if (par.get("L") == a.L and abs(par.get("T", 0) - a.T) < 1e-9
                and abs(par.get("h", 0) - a.h) < 1e-9
                and abs(par.get("Delta", 0.2) - a.Delta) < 1e-12):
            add(par["M"], e["est_rb_mean"], e["est_rb_sem"], p.name)
    p = rd / "m_scan_L8.json"
    if p.exists():
        d = json.load(open(p))
        for rec in d["scan"]:
            add(rec["M"], rec["est_rb"], rec["est_rb_sem"], "m_scan_L8.json")
    p = rd / "validate.json"
    if p.exists():
        d = json.load(open(p))
        for c in d["ed_checks"]:
            if c["name"] == "L8_target":
                add(c["M"], c["est_rb"], c["est_rb_sem"], "validate.json")

    rows = []
    for M in sorted(per_M):
        vals = [x[0] for x in per_M[M]]
        sems = [x[1] for x in per_M[M]]
        m, s = wcombine(vals, sems)
        rows.append(dict(M=M, est_rb=m, est_rb_sem=s, n_runs=len(vals),
                         sources=[x[2] for x in per_M[M]]))
    Ms = np.array([r["M"] for r in rows], float)
    ys = np.array([r["est_rb"] for r in rows])
    ss = np.array([r["est_rb_sem"] for r in rows])
    out = dict(rows=rows, ed_L8=ED_L8, ed_L10=ED_L10,
               transfer_L8=TR_L8, comparisons={})
    # raw target (production M=32): prefer the high-precision run
    prefixes = ("D03_", "") if abs(a.Delta - 0.2) > 1e-9 else ("",)
    for nm in [pre + s for pre in prefixes for s in ("target_L8_M32_hi.json", "target_L8_M32.json")]:
        tp = rd / nm
        if tp.exists():
            e = json.load(open(tp))["estimator"]
            out["target_M32"] = dict(run=nm, est=e["est_mean"], est_sem=e["est_sem"],
                                     est_rb=e["est_rb_mean"], est_rb_sem=e["est_rb_sem"],
                                     z_rb_vs_ed=(e["est_rb_mean"] - ED_L8) / e["est_rb_sem"])
            break
    # 1/M^2 weighted linear fit (all combined M rows)
    A = np.vstack([np.ones_like(Ms), 1.0 / Ms ** 2]).T
    W = np.diag(1.0 / ss ** 2)
    cov = np.linalg.inv(A.T @ W @ A)
    coef = cov @ (A.T @ W @ ys)
    a_inf, c = float(coef[0]), float(coef[1])
    a_sem = float(math.sqrt(cov[0, 0]))
    resid = ys - A @ coef
    chi2 = float(np.sum((resid / ss) ** 2))
    out["trotter_fit"] = dict(
        a_inf=a_inf, a_inf_sem=a_sem, c=c,
        chi2=chi2, dof=max(len(ys) - 2, 1),
        z_vs_ed=(a_inf - ED_L8) / a_sem,
        z_vs_transfer=(a_inf - TR_L8) / a_sem,
    )
    # fit using only M>=32 rows
    sel = Ms >= 32
    if sel.sum() >= 2:
        A2 = np.vstack([np.ones(sel.sum()), 1.0 / Ms[sel] ** 2]).T
        W2 = np.diag(1.0 / ss[sel] ** 2)
        cov2 = np.linalg.inv(A2.T @ W2 @ A2)
        coef2 = cov2 @ (A2.T @ W2 @ ys[sel])
        out["trotter_fit_Mge32"] = dict(a_inf=float(coef2[0]),
                                        a_inf_sem=float(math.sqrt(cov2[0, 0])),
                                        c=float(coef2[1]),
                                        chi2=float(np.sum(((ys[sel] - A2 @ coef2) / ss[sel]) ** 2)),
                                        dof=max(int(sel.sum()) - 2, 1))
    txt = json.dumps(out, indent=2)
    print(txt)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as f:
            f.write(txt + "\n")


if __name__ == "__main__":
    main()
