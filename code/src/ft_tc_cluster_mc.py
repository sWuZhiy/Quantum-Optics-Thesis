"""Swendsen-Wang cluster MC for the Suzuki-Trotter (worldline) representation of
H = J sum zz + (Delta/2) sum z - (h/2) sum x   (rotated basis; positive weights).

Weight: exp(Ks sum_spatial s s' + Kt sum_temporal s s' + H sum s)
  Ks = dt*|J|  (dt=beta/M),  Kt = 0.5*ln(coth(u)), u=dt*h/2,
  H = -dt*Delta/2.
Ghost-spin trick for the field H (ghost spin = sign(H) = -1).
Observable: <Sigma sigma^x>_rot = <T>/M, T = sum[tanh u (equal), coth u (diff)].
"""
import argparse, json, math
import numpy as np

def run_cluster(L, M, beta, h, J=-0.2, Delta=0.2, n_updates=500, thermal=100,
                seed=0, meas_every=1):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    rng = np.random.default_rng(seed)
    dt = beta / M
    u = dt * h / 2.0
    Ks = dt * abs(J)
    Kt = 0.5 * math.log(1.0 / math.tanh(u)) if u > 0 else 0.0
    Hf = -dt * Delta / 2.0
    ps = 1.0 - math.exp(-2.0 * Ks)
    pt = 1.0 - math.exp(-2.0 * Kt)
    ph = 1.0 - math.exp(-2.0 * abs(Hf))
    ghost_spin = -1.0 if Hf < 0 else 1.0
    s = rng.choice([-1, 1], size=(M, L)).astype(np.int8)
    N = M * L
    idx = np.arange(N).reshape(M, L)
    nb_r = np.roll(idx, -1, axis=1).ravel()
    nb_d = np.roll(idx, -1, axis=0).ravel()
    a = idx.ravel()
    tanh_u, coth_u = math.tanh(u), 1.0 / math.tanh(u)
    nobs = 0; Tacc = 0.0; T2 = 0.0; Ecl = 0.0
    for it in range(n_updates + thermal):
        sf = s.ravel()
        edges_u = []; edges_v = []
        # spatial
        eqs = (sf == sf[nb_r])
        m = eqs & (rng.random(N) < ps)
        edges_u.append(a[m]); edges_v.append(nb_r[m])
        # temporal
        eqt = (sf == sf[nb_d])
        m = eqt & (rng.random(N) < pt)
        edges_u.append(a[m]); edges_v.append(nb_d[m])
        # ghost
        mg = (sf == ghost_spin) & (rng.random(N) < ph)
        edges_u.append(a[mg]); edges_v.append(np.full(mg.sum(), N))
        uu = np.concatenate(edges_u); vv = np.concatenate(edges_v)
        if len(uu) > 0:
            g = csr_matrix((np.ones(len(uu)), (uu, vv)), shape=(N + 1, N + 1))
            ncomp, labels = connected_components(g, directed=False)
        else:
            labels = np.arange(N + 1)
            ncomp = N + 1
        gl = labels[N]
        coin = rng.random(ncomp) < 0.5
        flip = coin[labels[:N]] & (labels[:N] != gl)
        s = (sf.reshape(M, L) * np.where(flip.reshape(M, L), -1, 1)).astype(np.int8)
        if it >= thermal and (it - thermal) % meas_every == 0:
            eq = (s == np.roll(s, -1, axis=0))
            Tsum = float(np.sum(np.where(eq, tanh_u, coth_u)))
            Tacc += Tsum / M; T2 += (Tsum / M) ** 2; nobs += 1
    mean = Tacc / nobs
    sem = math.sqrt(max(0.0, T2 / nobs - mean * mean) / nobs)
    return {"T_mean": mean, "T_sem": sem, "n_samples": nobs}

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--L", type=int, default=4); p.add_argument("--M", type=int, default=16)
    p.add_argument("--T", type=float, default=1.0); p.add_argument("--h", type=float, default=0.05)
    p.add_argument("--updates", type=int, default=2000); p.add_argument("--thermal", type=int, default=200)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    print(json.dumps(run_cluster(a.L, a.M, 1.0/a.T, a.h, n_updates=a.updates, thermal=a.thermal, seed=a.seed)))
