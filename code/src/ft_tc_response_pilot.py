"""Pilot: high-precision response integral D_{g_local}(h) at one representative point.

D_{g0}(h) = int_0^h [ m_x(x)/2 - 2 a2 x ] dx, with a2 = -omega/(16 g0^2), g0=g_local.
m_x(T,x) = (f(x+delta)-f(x-delta))/delta (since df/dh = m_x/2).
Trotter transfer matrix evaluated in 45-digit Decimal (same M=5..12 as precision.py);
M->inf via Lagrange intercept in 1/M^2 on the windows (5-11),(6-12),(5-12).
"""
import argparse
import json
import math
from decimal import Decimal as D, localcontext
from pathlib import Path

from ft_tc_main_slice import write_json, sha256
from ft_tc_normal_curvature import normal_curvature
from ft_tc_transfer_precision import decimal_f, intercept

J = -0.2
DELTA = 0.2
OMEGA = 1.0
WINDOWS = ((5, 11), (6, 12), (5, 12))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True, help="path to T0.257000.json")
    p.add_argument("--n", type=int, default=8, help="Simpson intervals (even)")
    p.add_argument("--delta", type=float, default=1e-6)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    v = json.loads(args.run.read_text(encoding="utf-8"))
    T = v["T"]
    g_local = v["g_local"]
    probe0 = next(x for x in v["probes"] if x["offset"] == 0)
    h_star = probe0["h"]
    g_c = v["center"]
    a2 = -OMEGA / (16 * g_local * g_local)
    n = args.n
    assert n % 2 == 0
    hs = [h_star * k / n for k in range(1, n + 1)]
    delta = args.delta
    m_range = list(range(5, 13))
    rows = []
    with localcontext() as ctx:
        ctx.prec = 45
        Td, Jd, Dd = D(str(T)), D(str(J)), D(str(DELTA))
        hd = D(str(delta))
        tot = {}
        for h in hs:
            hplus = D(str(h)) + hd
            hminus = D(str(h)) - hd
            m_M = {}
            for m in m_range:
                fp, _ = decimal_f(Td, Jd, Dd, hplus, m)
                fm, _ = decimal_f(Td, Jd, Dd, hminus, m)
                m_M[m] = (fp - fm) / hd     # m_x = df/dh * 2? no: df/dh=m_x/2 -> m_x = 2*df/dh = (fp-fm)/delta
            # actually df/dh = (fp-fm)/(2 delta) = m_x/2 -> m_x = (fp-fm)/delta. OK.
            est = {f"{lo}-{hi}": intercept({m: m_M[m] for m in range(lo, hi + 1)})
                   for lo, hi in WINDOWS}
            rows.append({"h": h, "m_M": {str(k): str(val) for k, val in m_M.items()},
                         "m_extrap": {k: str(val) for k, val in est.items()}})
            tot[h] = est
            print("h=%.6g  m(5-12)=%s" % (h, est["5-12"]), flush=True)
        # composite Simpson for integrand g(x)=m_x/2 - 2 a2 x, using m_5-12
        def integ(h):
            return float(tot[h]["5-12"]) / 2 - 2 * a2 * h
        gvals = [0.0] + [integ(h) for h in hs]
        x = [0.0] + hs
        D_val = 0.0
        for i in range(0, n, 2):
            D_val += (x[i + 2] - x[i]) / 6 * (gvals[i] + 4 * gvals[i + 1] + gvals[i + 2])
        # direct D_{g_local}(h*) from the main window
        Dmain = probe0["D"]["values"]["main"]
        df_main = Dmain - OMEGA * h_star * h_star / (16 * g_c * g_c)
        D_direct = OMEGA * h_star * h_star / (16 * g_local * g_local) + df_main
        out = {"T": T, "h_star": h_star, "g_local": g_local, "g_c": g_c, "a2": a2,
               "rows": rows, "D_response_5-12": D_val, "D_direct_main": D_direct,
               "diff": D_val - D_direct}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=1), encoding="utf-8")
        print("D_response = %.6e  D_direct = %.6e  diff = %.3e" % (D_val, D_direct, D_val - D_direct))


if __name__ == "__main__":
    main()
