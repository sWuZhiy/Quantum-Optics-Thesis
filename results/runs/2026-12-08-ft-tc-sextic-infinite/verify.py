"""Cross-check the infinite-chain sixth coefficient against independent limits."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code" / "src"))

from ft_tc_landau_paths import landau_coefficients  # noqa: E402
from ft_tc_quartic import infinite_chain as quartic_infinite  # noqa: E402
from ft_tc_sextic_infinite import (finite_coefficients_from_transfer,
                                  infinite_coefficients)  # noqa: E402


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_spin_a6(T: float, Delta: float) -> float:
    x = Delta / (2.0 * T)
    tanh = math.tanh(x)
    sech_sq = 1.0 - tanh * tanh
    return (-tanh / (32.0 * Delta**5)
            + sech_sq / (64.0 * T * Delta**4)
            + sech_sq * tanh / (192.0 * T**2 * Delta**3))


def main() -> None:
    T, J, Delta = 0.257263616274686, -0.2, 0.2
    inf = infinite_coefficients(T, J, Delta)
    quartic = quartic_infinite(T, J, Delta)
    finite = []
    for N in (6, 8, 10, 12, 16, 24, 32):
        row = finite_coefficients_from_transfer(T, J, Delta, N)
        row["difference_from_infinite_a6"] = row["a6"] - inf["a6"]
        if N in (6, 8):
            path = landau_coefficients(T, J, Delta, N, 6)
            row["independent_path_a6"] = path["a6"]
            row["path_transfer_difference"] = path["a6"] - row["a6"]
        finite.append(row)

    jzero = infinite_coefficients(T, 0.0, Delta)
    exact_jzero = independent_spin_a6(T, Delta)
    afm = infinite_coefficients(0.4, 0.2, 0.3)
    afm_quartic = quartic_infinite(0.4, 0.2, 0.3)
    assert abs(inf["a2"] - quartic["a2"]) < 1e-12
    assert abs(inf["a4"] - quartic["a4"]) < 1e-12
    assert abs(jzero["a6"] - exact_jzero) < 1e-12
    assert abs(afm["a2"] - afm_quartic["a2"]) < 1e-12
    assert abs(afm["a4"] - afm_quartic["a4"]) < 1e-12
    assert all(abs(row.get("path_transfer_difference", 0.0)) < 1e-11 for row in finite)

    source = ROOT / "code" / "src"
    print(json.dumps({
        "parameters": {"T": T, "J": J, "Delta": Delta,
                       "J_zero": 0.0, "afm_case": {"T": 0.4, "J": 0.2, "Delta": 0.3}},
        "seed": None,
        "source_sha256": {name: sha(source / name) for name in (
            "ft_tc_sextic_infinite.py", "ft_tc_landau_paths.py", "ft_tc_quartic.py")},
        "infinite": inf,
        "existing_quartic": {key: quartic[key] for key in ("a2", "a4")},
        "finite_transfer": finite,
        "J_zero_infinite": jzero,
        "J_zero_closed_a6": exact_jzero,
        "afm_infinite": afm,
        "afm_existing_quartic": {key: afm_quartic[key] for key in ("a2", "a4")},
        "verification_scope": (
            "Finite-dimensional thermodynamic-limit representation evaluated in "
            "floating point; no rigorous positivity interval or global phase check."),
    }, indent=2))


if __name__ == "__main__":
    main()
