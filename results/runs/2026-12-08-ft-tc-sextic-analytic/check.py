"""Independent quadrature and J=0 checks for the sixth-order path formula."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code" / "src"))

from ft_tc_landau_paths import confluent_simplex, landau_coefficients  # noqa: E402


def main() -> None:
    temperature = 0.257263616274686
    beta = 1.0 / temperature
    nodes, weights = np.polynomial.legendre.leggauss(64)
    durations = beta * (nodes + 1.0) / 2.0
    rows = []
    for gap in (-1.0, 0.0, 0.4, 1.2):
        analytic_integral = beta / 2.0 * float(np.dot(
            weights, durations**2 * (beta - durations)**3
            * np.exp(-gap * durations) / 12.0))
        divided_difference = confluent_simplex(
            beta, (0.0, gap, 0.0, gap, 0.0, gap, 0.0))
        rows.append({"gap": gap, "integral": analytic_integral,
                     "divided_difference": divided_difference,
                     "absolute_difference": abs(analytic_integral - divided_difference)})

    delta = 0.2
    x = delta / (2.0 * temperature)
    tanh = math.tanh(x)
    sech_sq = 1.0 - tanh * tanh
    independent_spin_a6 = (
        -tanh / (32.0 * delta**5)
        + sech_sq / (64.0 * temperature * delta**4)
        + sech_sq * tanh / (192.0 * temperature**2 * delta**3)
    )
    path_a6 = landau_coefficients(temperature, 0.0, delta, 6)["a6"]
    source = ROOT / "code" / "src" / "ft_tc_landau_paths.py"
    print(json.dumps({
        "parameters": {"T": temperature, "J": 0.0, "Delta": delta,
                       "N": 6, "quadrature_points": 64,
                       "gaps": [-1.0, 0.0, 0.4, 1.2]},
        "seed": None,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "single_site_kernel": rows,
        "independent_spin_a6": independent_spin_a6,
        "finite_path_a6": path_a6,
        "a6_absolute_difference": abs(independent_spin_a6 - path_a6),
    }, indent=2))


if __name__ == "__main__":
    main()
