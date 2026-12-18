"""Pilot: finite-T purification MPS benchmark at a representative point.

Delta=.2, J=-.2, T=.2570 (beta=3.8911), h = coexistence h*=0.036075769.
Computes df = f(h)-f(0) via thermodynamic integration over beta:
  beta F(beta) = int_0^beta <H>(beta') d beta',  beta in [0, 1/T].
Uses TeNPy PurificationTEBD (imaginary time, second-order Trotter), open chain L,
chi_max truncation, dt.
"""
import argparse
import json
import warnings

import numpy as np

warnings.filterwarnings("ignore")

from tenpy.algorithms.purification import PurificationTEBD
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingModel, MPOModel, NearestNeighborModel
from tenpy.networks.purification_mps import PurificationMPS
from tenpy.networks.site import SpinHalfSite


def build(L, J, Delta, h):
    site = SpinHalfSite(conserve=None)
    lat = Chain(L, site, bc='open', bc_MPS='finite')
    M = CouplingModel(lat)
    for i in range(L - 1):
        M.add_coupling_term(J, i, i + 1, 'Sigmaz', 'Sigmaz')
    for i in range(L):
        M.add_onsite_term(Delta / 2, i, 'Sigmaz')
        M.add_onsite_term(h / 2, i, 'Sigmax')
    mpom = MPOModel(lat, M.calc_H_MPO())
    mpom.explicit_plus_hc = False
    return NearestNeighborModel.from_MPOModel(mpom)


def energy(psi, L, J, Delta, h):
    sz = psi.expectation_value("Sigmaz")
    sx = psi.expectation_value("Sigmax")
    E = (Delta / 2) * float(np.sum(sz)) + (h / 2) * float(np.sum(sx))
    for i in range(L - 1):
        E += J * float(psi.expectation_value_term([("Sigmaz", i), ("Sigmaz", i + 1)]))
    return E


def run(L, chi, dt, h, beta_max, dbeta, J=-0.2, Delta=0.2):
    nn = build(L, J, Delta, h)
    psi = PurificationMPS.from_infiniteT(nn.lat.mps_sites(), bc='finite')
    opts = {"dt": dt, "trunc_params": {"chi_max": chi, "svd_min": 1e-14}}
    eng = PurificationTEBD(psi, nn, opts)
    n = int(round(beta_max / dbeta))
    betas = [0.0]
    energies = [0.0]
    for k in range(n):
        # empirical calibration (verified against ED at L=8..12): the state after
        # run_imaginary(t) equals exp(-2 t H) -> physical beta = 2*|evolved_time|.
        eng.run_imaginary(dbeta / 2.0)
        b = 2.0 * (-float(eng.evolved_time.imag))
        betas.append(b)
        energies.append(energy(psi, L, J, Delta, h))
    return betas, energies


def integrate(betas, energies):
    # trapezoid of E over beta, returns list of beta*F(beta) at each beta
    out = [0.0]
    for k in range(1, len(betas)):
        out.append(out[-1] + 0.5 * (energies[k] + energies[k - 1]) * (betas[k] - betas[k - 1]))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--L", type=int, default=16)
    p.add_argument("--chi", type=int, default=64)
    p.add_argument("--dt", type=float, default=0.05)
    p.add_argument("--T", type=float, default=0.2570)
    p.add_argument("--h", type=float, default=0.036075769009898784)
    p.add_argument("--dbeta", type=float, default=0.25)
    p.add_argument("--out", required=True)
    args = p.parse_args()
    beta_max = 1.0 / args.T
    b1, e1 = run(args.L, args.chi, args.dt, args.h, beta_max, args.dbeta)
    b0, e0 = run(args.L, args.chi, args.dt, 0.0, beta_max, args.dbeta)
    # make sure betas match (same n)
    dE = [e1[i] - e0[i] for i in range(len(b1))]
    I = integrate(b1, dE)
    df = I[-1] / b1[-1] / args.L
    # direct value from transfer-matrix main window: at coexistence D_main=0
    # f(h)-f(0) = -omega h^2/(16 g_c^2)  (from the run JSON; filled by caller)
    res = {"L": args.L, "chi": args.chi, "dt": args.dt, "T": args.T, "h": args.h,
           "beta_max": beta_max, "dbeta": args.dbeta,
           "betas": b1, "E_h": e1, "E_0": e0, "dE": dE, "I_beta": I,
           "df_mps": df}
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("df_mps = %.6e" % df)


if __name__ == "__main__":
    main()
