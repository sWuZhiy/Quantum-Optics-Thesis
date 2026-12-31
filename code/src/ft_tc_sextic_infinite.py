"""Infinite-chain zero-field a2/a4/a6 via local paths and a 16-state transfer matrix.

Model: H_spin(h) = J sum sz_i sz_(i+1) + Delta/2 sum sz_i
                   + h/2 sum sx_i, with hbar=k_B=1 and T>0.

This is an exact-in-infinite-chain, finite-order expansion in h, subject to
floating-point evaluation of finite-dimensional kernels and eigenproblems.
It is not a closed form for the free energy at arbitrary h and does not check
global phase-boundary preemption.
"""

from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from functools import lru_cache
import hashlib
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from ft_tc_landau_paths import confluent_simplex


SPINS = (-1, 1)
ZERO = Decimal(0)
PATTERNS_22 = tuple(sorted(set(permutations((0, 0, 1, 1)))))
PATTERNS_42 = tuple(sorted(set(permutations((0, 0, 0, 0, 1, 1)))))
PATTERNS_222 = tuple(sorted(set(permutations((0, 0, 1, 1, 2, 2)))))


@lru_cache(maxsize=None)
def _kernel(beta: float, nodes: tuple[Decimal | float, ...]) -> float:
    # Repeated energies use exact confluent derivatives. Genuine near-ties
    # can lose roughly -log10(beta * spacing) digits at each subtraction.
    # Retain guard digits without merging physically distinct energies.
    xs = tuple(sorted(x if isinstance(x, Decimal) else Decimal(str(x)) for x in nodes))
    spacing = min((y-x for x, y in zip(xs, xs[1:]) if x != y), default=None)
    precision = 60
    if spacing is not None:
        lost = max(0, -Decimal(str(beta)).adjusted()-spacing.adjusted())
        precision = max(precision, 35+(len(xs)-1)*(lost+1))
    return confluent_simplex(beta, xs, precision=precision)


def _path_sum(beta: float, gaps: tuple[Decimal, ...], patterns) -> float:
    total = 0.0
    for pattern in patterns:
        mask = 0
        nodes = [ZERO]
        for site in pattern:
            mask ^= 1 << site
            nodes.append(gaps[mask])
        if mask != 0:
            raise AssertionError("path did not return")
        total += _kernel(beta, tuple(sorted(nodes)))
    return total


def _single(beta: float, gap: Decimal):
    b = _kernel(beta, (ZERO, ZERO, gap))
    c = _kernel(beta, (ZERO, ZERO, ZERO, gap, gap))
    d = _kernel(beta, (ZERO, ZERO, ZERO, ZERO, gap, gap, gap))
    return b, c, d


def _pair(beta: float, a: Decimal, b: Decimal, c: Decimal):
    gaps = (ZERO, a, b, c)
    return (_path_sum(beta, gaps, PATTERNS_22),
            _path_sum(beta, gaps, PATTERNS_42))


def _triple(beta: float, a: Decimal, b: Decimal, c: Decimal,
            ab: Decimal, ac: Decimal, bc: Decimal, abc: Decimal):
    gaps = (ZERO, a, b, ab, c, ac, bc, abc)
    return _path_sum(beta, gaps, PATTERNS_222)


def _window_gaps(J, Delta, window):
    """Form exact linear combinations of the supplied decimal couplings.

    Forming gaps in binary before conversion used to split identical
    energies (e.g. 0.8 and 0.8000000000000003 at J=-0.2, Delta=0).
    A sixth-order divided difference can then lose all 60 working digits.
    """
    l, s, t, r, u = window
    j, d = Decimal(str(J)), Decimal(str(Delta))
    with localcontext() as ctx:
        # Cover all places from the leading to the last decimal digit
        # of either input, plus carries for the integer coefficients.
        ctx.prec = max(j.adjusted(), d.adjusted()) - min(
            j.as_tuple().exponent, d.as_tuple().exponent) + 4
        a = -s * (d + 2*j*(l+t))
        b = -t * (d + 2*j*(s+r))
        c = -r * (d + 2*j*(t+u))
        ab = a + b + 4*j*s*t
        bc = b + c + 4*j*t*r
        ac = a + c  # first and third active sites share no Ising bond
        abc = a + b + c + 4*j*(s*t+t*r)
    return a, b, c, ab, ac, bc, abc


def _local_potentials(beta: float, J: float, Delta: float,
                      window: tuple[int, int, int, int, int]):
    a, b, c, ab, ac, bc, abc = _window_gaps(J, Delta, window)

    ba, ca, da = _single(beta, a)
    bb, cb, _ = _single(beta, b)
    bc_single, _, _ = _single(beta, c)
    k22_ab, k42_ab = _pair(beta, a, b, ab)
    _, k42_ba = _pair(beta, b, a, ab)
    k22_bc, _ = _pair(beta, b, c, bc)
    k222 = _triple(beta, a, b, c, ab, ac, bc, abc)

    e_ab = k22_ab - ba * bb
    e_bc = k22_bc - bb * bc_single
    l_ab = k42_ab - ca * bb
    l_ba = k42_ba - cb * ba
    u_abc = k222 - ba * bb * bc_single - e_ab * bc_single - e_bc * ba

    # log R_s(h) = h^2 sum A_i + h^4 sum B_i + h^6 sum C_i.
    A = ba / 4.0
    B = (ca - ba * ba / 2.0 + e_ab) / 16.0
    C = (da - ba * ca + ba**3 / 3.0
         + l_ab + l_ba - (ba + bb) * e_ab
         + u_abc) / 64.0
    return A, B, C


def _transfer_matrices(T: float, J: float, Delta: float):
    beta = 1.0 / T
    states = tuple(product(SPINS, repeat=4))
    idx = {state: i for i, state in enumerate(states)}
    mats = [np.zeros((16, 16), dtype=np.float64) for _ in range(4)]
    for state in states:
        l, s, t, r = state
        row = idx[state]
        for u in SPINS:
            col = idx[(s, t, r, u)]
            A, B, C = _local_potentials(beta, J, Delta, (l, s, t, r, u))
            base = np.exp(-beta * (J * r * u + Delta * (r + u) / 4.0))
            factors = (1.0, A, B + A * A / 2.0,
                       C + A * B + A**3 / 6.0)
            for m, factor in zip(mats, factors):
                m[row, col] = base * factor
    return mats


def infinite_coefficients(T: float, J: float, Delta: float):
    """Return h^2/h^4/h^6 coefficients of infinite-chain matter free energy."""
    if T <= 0:
        raise ValueError("T must be positive")
    m0, m1, m2, m3 = _transfer_matrices(T, J, Delta)
    values, vectors = np.linalg.eig(m0)
    k = int(np.argmax(values.real))
    lam0 = float(values[k].real)
    right = vectors[:, k].real
    left_values, left_vectors = np.linalg.eig(m0.T)
    kl = int(np.argmin(abs(left_values - lam0)))
    left = left_vectors[:, kl].real
    left /= left @ right
    eye = np.eye(16)
    solve_matrix = lam0 * eye - m0 + np.outer(right, left)

    lam1 = float(left @ m1 @ right)
    r1 = np.linalg.solve(solve_matrix, (m1 - lam1 * eye) @ right)
    lam2 = float(left @ (m2 @ right + m1 @ r1))
    r2 = np.linalg.solve(solve_matrix,
                         (m1 - lam1 * eye) @ r1 + (m2 - lam2 * eye) @ right)
    lam3 = float(left @ (m3 @ right + m2 @ r1 + m1 @ r2))

    c1 = lam1 / lam0
    c2 = lam2 / lam0 - lam1**2 / (2.0 * lam0**2)
    c3 = (lam3 / lam0 - lam1 * lam2 / lam0**2
          + lam1**3 / (3.0 * lam0**3))
    return {"T": T, "J": J, "Delta": Delta,
            "a2": -T * c1, "a4": -T * c2, "a6": -T * c3,
            "lambda_zero": lam0,
            "condition_number": float(np.linalg.cond(solve_matrix)),
            "kernel_cache": _kernel.cache_info()._asdict()}


def finite_coefficients_from_transfer(T: float, J: float, Delta: float,
                                      N: int):
    """Finite periodic-chain coefficients from trace(M(t)^N), t=h^2, N>=5."""
    if T <= 0 or N < 5:
        raise ValueError("require T>0 and N>=5")
    mats = _transfer_matrices(T, J, Delta)
    powers = [np.eye(16)] + [np.zeros((16, 16)) for _ in range(3)]
    for _ in range(N):
        powers = [sum((powers[k - j] @ mats[j] for j in range(k + 1)),
                      np.zeros((16, 16))) for k in range(4)]
    traces = [float(np.trace(mat)) for mat in powers]
    z2, z4, z6 = (traces[k] / traces[0] for k in (1, 2, 3))
    return {"N": N, "a2": -T / N * z2,
            "a4": -T / N * (z4 - z2**2 / 2.0),
            "a6": -T / N * (z6 - z2 * z4 + z2**3 / 3.0)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--T", type=float, required=True)
    parser.add_argument("--J", type=float, required=True)
    parser.add_argument("--Delta", type=float, required=True)
    args = parser.parse_args()
    result = infinite_coefficients(args.T, args.J, args.Delta)
    result["seed"] = None
    result["source_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
