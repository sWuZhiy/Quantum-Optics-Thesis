"""Worldline MC with 'flip a random time interval' Metropolis moves for the
Suzuki-Trotter representation of the mixed-field Ising chain (rotated basis).

H = J sum zz + (Delta/2) sum z - (h/2) sum x; beta=1/T; M slices (dt=beta/M).
Weight: exp(-dt sum_k E_cl(s_k)) * prod_{i,k} [cosh u if s_{i,k}=s_{i,k+1} else sinh u],
u=dt*h/2.  A move picks a site i and two random slices k1,k2 and flips s_i on the
cyclic interval [k1,k2).  This allows creating/annihilating a kink pair (the
single-spin Metropolis cannot, since creation costs ~u^2 per single interval).
Observable: <Sigma sigma^x>_rot = <T>/M with T=sum[tanh u / coth u].
"""
import argparse, json, math
import numpy as np

def run_interval(L, M, beta, h, J=-0.2, Delta=0.2, n_proposals=200000, thermal_frac=0.2,
                 seed=0, meas_every=200):
    rng = np.random.default_rng(seed)
    dt = beta / M
    u = dt * h / 2.0
    lC = math.log(math.cosh(u)); lS = math.log(math.sinh(u))
    tanh_u, coth_u = math.tanh(u), 1.0 / math.tanh(u)
    s = rng.choice([-1, 1], size=(M, L)).astype(np.int8)
    ks = np.arange(M)
    # precompute neighbors index arrays
    left = (np.arange(L) - 1) % L
    right = (np.arange(L) + 1) % L
    Tacc = []; Ecl = []
    therm = int(n_proposals * thermal_frac)
    for t in range(n_proposals):
        i = rng.integers(L)
        k1 = rng.integers(M); k2 = rng.integers(M)
        if k1 == k2:
            continue
        # interval slices: k1, k1+1, ..., k2-1 cyclic
        if k2 > k1:
            sl = np.arange(k1, k2)
        else:
            sl = np.concatenate([np.arange(k1, M), np.arange(0, k2)])
        si = s[sl, i].astype(np.float64)
        sl_l = s[sl, left[i]].astype(np.float64)
        sl_r = s[sl, right[i]].astype(np.float64)
        dcl = 2.0 * dt * si * (J * (sl_l + sl_r) + Delta / 2.0)
        # boundary bonds k1 and k2 (in cyclic time)
        kp1 = (k1 - 1) % M
        kp2 = (k2 - 1) % M
        b1 = s[kp1, i]; a1 = s[k1, i]
        b2 = s[kp2, i]; a2 = s[k2, i]
        d1 = (lS - lC) if a1 == b1 else (lC - lS)
        d2 = (lS - lC) if a2 == b2 else (lC - lS)
        dlogW = float(np.sum(dcl)) + d1 + d2
        if math.log(rng.random()) < dlogW:
            s[sl, i] = -s[sl, i]
        if t >= therm and (t - therm) % meas_every == 0:
            eq = (s == np.roll(s, -1, axis=0))
            Tacc.append(float(np.sum(np.where(eq, tanh_u, coth_u))) / M)
    arr = np.array(Tacc)
    return {"T_mean": float(arr.mean()), "T_sem": float(arr.std(ddof=1)/math.sqrt(len(arr))),
            "n_samples": len(arr)}

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--L", type=int, default=4); p.add_argument("--M", type=int, default=16)
    p.add_argument("--T", type=float, default=1.0); p.add_argument("--h", type=float, default=0.05)
    p.add_argument("--prop", type=int, default=200000); p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    print(json.dumps(run_interval(a.L, a.M, 1.0/a.T, a.h, n_proposals=a.prop, seed=a.seed)))
