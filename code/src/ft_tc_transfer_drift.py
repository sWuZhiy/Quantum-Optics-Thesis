"""Cluster-order drift and coupling-sensitivity check at the two closest FT-TC sections.

Reads the audited transfer-close run, extends the open-chain NLCE to one higher
cluster order (L=13) at every probe field and at h=0, and reports the Aitken
windows (up to L=12) and (up to L=13) so the NLCE-order drift can be compared
with the reported resolution.  Also reports finite-difference slopes dphi/dg
from the probes (coupling sensitivity of the minimum position).
"""
import argparse
import json
from pathlib import Path
import platform

import numpy as np

from ft_tc_main_slice import sha256, write_json
from ft_tc_nlce import open_total_free_energy
from ft_tc_thermal_threshold import aitken_last_three

OMEGA_DEFAULT = 1.0


def windows(F):
    """F: open-chain totals ordered by increasing cluster length."""
    seq = [b - a for a, b in zip(F, F[1:])]
    return {"F": F, "raw": seq,
            "w_prev": aitken_last_three(seq[:-1]),
            "w_last": aitken_last_three(seq)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True, help="transfer-close run dir")
    p.add_argument("--order", type=int, default=13)
    p.add_argument("--omega", type=float, default=OMEGA_DEFAULT)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    OMEGA = args.omega
    out = dict(parameters=dict(omega=OMEGA, order=args.order),
               source_sha256={n: sha256(Path(__file__).parent / n) for n in
                              ("ft_tc_transfer_drift.py", "ft_tc_nlce.py")},
               numpy=np.__version__, platform=platform.platform(), seed=None,
               sections=[])
    for fn in sorted(args.run.glob("T0.*.json")):
        v = json.loads(fn.read_text(encoding="utf-8"))
        T, J, DELTA = v["transfer"]["params"]
        glocal, center = v["g_local"], v["center"]
        n0 = v["normal_nlce"]
        F0 = list(n0["F"]) + [open_total_free_energy(T, J, DELTA, 0.0, args.order)]
        sec = {"T": T, "J": J, "Delta": DELTA, "g_local": glocal, "center": center,
               "normal": windows(F0),
               "normal_old_windows": {"prev": n0["previous"], "last": n0["last"]},
               "fields": []}
        for pr in v["probes"]:
            off, h = pr["offset"], pr["h"]
            g = center + off
            n = pr["nlce"]
            F = list(n["F"]) + [open_total_free_energy(T, J, DELTA, h, args.order)]
            w = windows(F)
            cost = OMEGA * h * h / (16 * g * g)
            d = {k: cost + w[k] - sec["normal"][k] for k in ("w_prev", "w_last")}
            d["old_prev"] = cost + n["previous"] - n0["previous"]
            d["old_last"] = cost + n["last"] - n0["last"]
            fine = pr["tracks"]["fine"]
            sec["fields"].append({
                "offset": off, "h": h, "g": g,
                "phi_fine": fine.get("phi"),
                "windows": w,
                "old": {"previous": n["previous"], "last": n["last"]},
                "D": d,
                "drift_new_window": abs(d["w_last"] - d["w_prev"]),
                "drift_last_change": abs(d["w_last"] - d["old_last"]),
            })
        sec["fields"].sort(key=lambda r: r["offset"])
        pts = [(r["g"], r["phi_fine"]) for r in sec["fields"]
               if r["phi_fine"] is not None]
        sec["dphi_dg_segments"] = [
            {"dg": g2 - g1, "dphi_dg": (p2 - p1) / (g2 - g1)}
            for (g1, p1), (g2, p2) in zip(pts, pts[1:]) if g2 != g1]
        out["sections"].append(sec)
    write_json(args.out, out)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
