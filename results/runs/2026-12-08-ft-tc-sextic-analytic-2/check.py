"""Verify the seven-class reduction of the 4+2 six-flip kernel."""

from __future__ import annotations

import hashlib
from itertools import permutations
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code" / "src"))
from ft_tc_landau_paths import confluent_simplex  # noqa: E402

T = 0.257263616274686
BETA = 1.0 / T
# (number of zero, i, j, ij nodes; number of ordered paths)
CLASSES = (
    (4, 2, 1, 0, 3),
    (3, 2, 1, 1, 4),
    (3, 3, 0, 1, 2),
    (3, 1, 2, 1, 2),
    (2, 1, 2, 2, 2),
    (2, 2, 1, 2, 1),
    (2, 0, 3, 2, 1),
)


def exhaustive(gap_i: float, gap_j: float, gap_ij: float) -> float:
    gaps = (0.0, gap_i, gap_j, gap_ij)
    total = 0.0
    for sequence in sorted(set(permutations((0, 0, 0, 0, 1, 1)))):
        mask = 0
        nodes = [0.0]
        for site in sequence:
            mask ^= 1 << site
            nodes.append(gaps[mask])
        assert mask == 0
        total += confluent_simplex(BETA, tuple(nodes))
    return total


def reduced(gap_i: float, gap_j: float, gap_ij: float) -> float:
    total = 0.0
    for n0, ni, nj, nij, multiplicity in CLASSES:
        nodes = ((0.0,) * n0 + (gap_i,) * ni + (gap_j,) * nj
                 + (gap_ij,) * nij)
        total += multiplicity * confluent_simplex(BETA, nodes)
    return total


def adjacent_42_check() -> dict:
    """Compare the 16-state infinite sum with a direct finite-ring average."""
    exchange, delta, n = -0.2, 0.2, 8
    spins = (-1, 1)
    K = np.array([[np.exp(-BETA * (exchange * l * s
                      + delta * (l + s) / 4.0)) for s in spins]
                  for l in spins])
    eigenvalues, eigenvectors = np.linalg.eigh(K)
    top = float(eigenvalues[-1])
    v = eigenvectors[:, -1]
    idx = {-1: 0, 1: 1}
    local = {}
    inf = 0.0
    finite_tm = 0.0
    tail = np.linalg.matrix_power(K, n - 3)
    normalization = float(np.trace(np.linalg.matrix_power(K, n)))
    for l, s, t, r in product(spins, repeat=4):
        a = -s * (delta + 2.0 * exchange * (l + t))
        b = -t * (delta + 2.0 * exchange * (s + r))
        c = a + b + 4.0 * exchange * s * t
        i4_a = confluent_simplex(BETA, (0.0, a, 0.0, a, 0.0))
        i4_b = confluent_simplex(BETA, (0.0, b, 0.0, b, 0.0))
        b1_a = confluent_simplex(BETA, (0.0, a, 0.0))
        b1_b = confluent_simplex(BETA, (0.0, b, 0.0))
        correction = (reduced(a, b, c) - i4_a * b1_b
                      + reduced(b, a, c) - i4_b * b1_a) / 64.0
        local[(l, s, t, r)] = correction
        bond_weight = K[idx[l], idx[s]] * K[idx[s], idx[t]] * K[idx[t], idx[r]]
        p_inf = v[idx[l]] * bond_weight * v[idx[r]] / top**3
        p_finite = bond_weight * tail[idx[r], idx[l]] / normalization
        inf += p_inf * correction
        finite_tm += p_finite * correction

    states = np.array(list(product(spins, repeat=n)), dtype=np.int8)
    energies = (exchange * np.sum(states * np.roll(states, -1, axis=1), axis=1)
                + delta / 2.0 * np.sum(states, axis=1))
    weights = np.exp(-BETA * (energies - min(energies)))
    weights /= sum(weights)
    finite_direct = sum(float(weight) * local[(int(row[-1]), int(row[0]),
                                               int(row[1]), int(row[2]))]
                        for row, weight in zip(states, weights))
    assert abs(finite_tm - finite_direct) < 1e-12
    return {"J": exchange, "Delta": delta, "N": n,
            "adjacent_z6_correction_per_site_infinite": inf,
            "adjacent_z6_correction_per_site_finite_transfer": finite_tm,
            "adjacent_z6_correction_per_site_finite_direct": finite_direct,
            "finite_transfer_direct_absolute_difference": abs(finite_tm - finite_direct)}


def main() -> None:
    a, b = 0.3, 0.7
    cases = []
    for c in (0.2, a + b):
        brute = exhaustive(a, b, c)
        seven = reduced(a, b, c)
        cases.append({"gap_i": a, "gap_j": b, "gap_ij": c,
                      "exhaustive_15": brute, "seven_classes": seven,
                      "absolute_difference": abs(brute - seven)})
    factorized = (confluent_simplex(BETA, (0.0, a, 0.0, a, 0.0))
                  * confluent_simplex(BETA, (0.0, b, 0.0)))
    cases[-1]["nonadjacent_factorized"] = factorized
    cases[-1]["factorization_absolute_difference"] = abs(
        cases[-1]["seven_classes"] - factorized)
    assert sum(row[-1] for row in CLASSES) == 15
    assert max(row["absolute_difference"] for row in cases) < 1e-12
    assert cases[-1]["factorization_absolute_difference"] < 1e-12
    three_site_classes: dict[tuple[int, ...], int] = {}
    for sequence in sorted(set(permutations((0, 0, 1, 1, 2, 2)))):
        mask = 0
        counts = [0] * 8
        counts[0] = 1
        for site in sequence:
            mask ^= 1 << site
            counts[mask] += 1
        assert mask == 0
        key = tuple(counts)
        three_site_classes[key] = three_site_classes.get(key, 0) + 1
    assert len(three_site_classes) == 43
    assert sum(three_site_classes.values()) == 90
    source = ROOT / "code" / "src" / "ft_tc_landau_paths.py"
    print(json.dumps({
        "parameters": {"T": T, "a": a, "b": b, "c_cases": [0.2, a + b]},
        "seed": None,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "class_multiplicities_sum": sum(row[-1] for row in CLASSES),
        "class_count": len(CLASSES),
        "three_site_ordered_path_count": 90,
        "three_site_node_multiset_count": len(three_site_classes),
        "checks": cases,
        "adjacent_42_check": adjacent_42_check(),
    }, indent=2))


if __name__ == "__main__":
    main()
