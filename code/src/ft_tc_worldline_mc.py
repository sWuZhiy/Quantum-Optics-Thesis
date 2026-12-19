"""Worldline (Suzuki-Trotter) quantum Monte Carlo for the mixed-field Ising chain.

H = J sum zz + (Delta/2) sum z + (h/2) sum x  (rotated to -h/2 x for positivity).
Discrete imaginary time M slices, beta=1/T, periodic in space (L) and time.
Weight: exp(-dt*sum_k E_cl(s_k)) * prod_{i,k} [cosh(u) if s_{i,k}=s_{i,k+1} else sinh(u)],
u = dt*h/2.  Local single-spin Metropolis on the (M,L) grid (checkerboard).
Observable: <sum_i sigma^x>_rot = <T>/M with T=sum [tanh u (equal) / coth u (differ)].
"""
import argparse, json, math
import numpy as np

def sweeps_run(L, M, beta, h, J=-0.2, Delta=0.2, n_sweeps=2000, thermal=500,
               seed=0, meas_every=5):
    assert M % 2 == 0 and L % 2 == 0
    rng = np.random.default_rng(seed)
    dt = beta / M
    u = dt * h / 2.0
    lC, lS = math.log(math.cosh(u)), math.log(math.sinh(u)) if u > 0 else -math.inf
    tanh_u, coth_u = math.tanh(u), (1.0/math.tanh(u) if u > 0 else math.inf)
    s = rng.choice([-1, 1], size=(M, L)).astype(np.int8)
    K, I = np.meshgrid(np.arange(M), np.arange(L), indexing='ij')
    colors = [((K + I) % 2 == p) for p in (0, 1)]
    idx = [np.argwhere(c) for c in colors]
    Ts = []; Ecls = []
    for sw in range(n_sweeps + thermal):
        for p in (0, 1):
            kk = idx[p][:, 0]; ii = idx[p][:, 1]
            b = s[kk, ii].astype(np.float64)
            a = s[kk, (ii - 1) % L].astype(np.float64)
            c = s[kk, (ii + 1) % L].astype(np.float64)
            bp = s[(kk - 1) % M, ii].astype(np.float64)
            bn = s[(kk + 1) % M, ii].astype(np.float64)
            dcls = 2.0 * dt * b * (J * (a + c) + Delta / 2.0)
            bef = np.where(bp == b, lC, lS) + np.where(bn == b, lC, lS)
            aft = np.where(bp == -b, lC, lS) + np.where(bn == -b, lC, lS)
            dlogW = dcls + aft - bef
            acc = np.log(rng.random(dlogW.size)) < dlogW
            s[kk[acc], ii[acc]] = (-s[kk[acc], ii[acc]]).astype(np.int8)
        if sw >= thermal and (sw - thermal) % meas_every == 0:
            eq = (s == np.roll(s, -1, axis=0))
            Tsum = float(np.sum(np.where(eq, tanh_u, coth_u)))
            Ts.append(Tsum / M)     # -> <Sigma sigma^x>_rot
            # classical energy per slice average
            sf = s.astype(np.float64)
            ecl = J * np.sum(sf * np.roll(sf, -1, axis=1)) + (Delta / 2) * np.sum(sf)
            Ecls.append(ecl / M)
    return {"T_mean": float(np.mean(Ts)), "T_sem": float(np.std(Ts)/math.sqrt(len(Ts))),
            "Ecl_mean": float(np.mean(Ecls)), "n_samples": len(Ts)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--L", type=int, default=8); p.add_argument("--M", type=int, default=64)
    p.add_argument("--T", type=float, default=0.2570); p.add_argument("--h", type=float, default=0.03)
    p.add_argument("--sweeps", type=int, default=2000); p.add_argument("--thermal", type=int, default=500)
    p.add_argument("--seed", type=int, default=0); p.add_argument("--out", default=None)
    a = p.parse_args()
    r = sweeps_run(a.L, a.M, 1.0/a.T, a.h, n_sweeps=a.sweeps, thermal=a.thermal, seed=a.seed)
    print(json.dumps(r))
    if a.out:
        json.dump(r, open(a.out, "w"))

if __name__ == "__main__":
    main()
