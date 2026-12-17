"""Translation-sector exact diagonalization for the periodic FT-TC chain.

The Hamiltonian is identical to :mod:`ft_tc_ed`, but the Hilbert space is
resolved into crystal-momentum sectors before dense diagonalization.  All
eigenvalues from all sectors are retained, so the finite-temperature free
energy is exact for the finite ring (up to floating-point diagonalization).
"""

from __future__ import annotations

from functools import lru_cache
import math
import time

import numpy as np


def rotate_left(state: int, N: int) -> int:
    mask = (1 << N) - 1
    return ((state << 1) & mask) | (state >> (N - 1))


@lru_cache(maxsize=None)
def translation_data(N: int) -> dict:
    """Return translation orbits and representative single-flip transitions."""
    if N < 3:
        raise ValueError("require N>=3")
    size = 1 << N
    orbit_of = np.full(size, -1, dtype=np.int32)
    shift_of = np.zeros(size, dtype=np.int16)
    representatives = []
    orbit_states = []
    for state in range(size):
        if orbit_of[state] >= 0:
            continue
        states = []
        value = state
        while value not in states:
            states.append(value)
            value = rotate_left(value, N)
        orbit = len(representatives)
        representatives.append(state)
        orbit_states.append(tuple(states))
        for shift, member in enumerate(states):
            orbit_of[member] = orbit
            shift_of[member] = shift
    lengths = np.array([len(states) for states in orbit_states], dtype=np.int16)
    transitions = []
    for representative in representatives:
        row = []
        for site in range(N):
            target = representative ^ (1 << site)
            row.append((int(orbit_of[target]), int(shift_of[target])))
        transitions.append(tuple(row))
    return {
        "representatives": np.array(representatives, dtype=np.int64),
        "lengths": lengths,
        "transitions": tuple(transitions),
    }


def allowed_orbits(N: int, momentum: int) -> np.ndarray:
    data = translation_data(N)
    return np.flatnonzero((momentum * data["lengths"]) % N == 0)


def sector_dimensions(N: int) -> list[int]:
    dimensions = [int(allowed_orbits(N, momentum).size)
                  for momentum in range(N)]
    if sum(dimensions) != 1 << N:
        raise RuntimeError("translation sectors do not span the Hilbert space")
    return dimensions


def _representative_energies(J: float, Delta: float, N: int) -> np.ndarray:
    representatives = translation_data(N)["representatives"]
    values = np.empty(representatives.size, dtype=float)
    for index, state_value in enumerate(representatives):
        state = int(state_value)
        rotated = rotate_left(state, N)
        domain_walls = (state ^ rotated).bit_count()
        magnetization = N - 2 * state.bit_count()
        values[index] = (J * (N - 2 * domain_walls)
                         + Delta * magnetization / 2.0)
    return values


def sector_matrix(J: float, Delta: float, h: float, N: int,
                  momentum: int, energies: np.ndarray | None = None) -> np.ndarray:
    """Build one exact crystal-momentum block of the periodic Hamiltonian."""
    if not 0 <= momentum < N:
        raise ValueError("momentum must satisfy 0 <= momentum < N")
    data = translation_data(N)
    selected = allowed_orbits(N, momentum)
    local_index = {int(orbit): index for index, orbit in enumerate(selected)}
    real_sector = momentum == 0 or 2 * momentum == N
    dtype = float if real_sector else complex
    matrix = np.zeros((selected.size, selected.size), dtype=dtype, order="F")
    if energies is None:
        energies = _representative_energies(J, Delta, N)
    matrix[np.arange(selected.size), np.arange(selected.size)] = energies[selected]
    wave_number = 2.0 * math.pi * momentum / N
    transverse = h / 2.0
    lengths = data["lengths"]
    for column, orbit_value in enumerate(selected):
        orbit = int(orbit_value)
        length_a = int(lengths[orbit])
        for target, shift in data["transitions"][orbit]:
            row = local_index.get(target)
            if row is None:
                continue
            amplitude = transverse * math.sqrt(length_a / int(lengths[target]))
            if real_sector:
                matrix[row, column] += amplitude * math.cos(wave_number * shift)
            else:
                matrix[row, column] += amplitude * np.exp(1j * wave_number * shift)
    return matrix


def _blocked_hermiticity_residual(matrix, block: int = 256) -> float:
    """max|A - A^H| computed in row blocks (no full-size temporary).

    A direct ``matrix - matrix.conj().T`` needs another n^2 array; for the
    N=20 complex momentum blocks that is 40.9 GiB on top of the matrix.
    """
    n = matrix.shape[0]
    worst = 0.0
    for start in range(0, n, block):
        stop = min(start + block, n)
        diff = matrix[start:stop] - matrix[:, start:stop].conj().T
        worst = max(worst, float(np.max(np.abs(diff))))
    return worst


def _inplace_eigvalsh(matrix):
    """Eigenvalues of a symmetric/Hermitian matrix via in-place LAPACK.

    ``numpy.linalg.eigvalsh`` works on a copy (another 20.5-40.9 GiB for the
    N=20 sectors).  SciPy passes the array straight to LAPACK when
    ``overwrite_a=True`` and the array is Fortran-ordered (``sector_matrix``
    allocates with ``order="F"``), so no n^2 copy is made.
    """
    from scipy.linalg import eigvalsh
    return eigvalsh(matrix, overwrite_a=True, check_finite=False, driver="evd")


def sector_eigenvalues(J: float, Delta: float, h: float, N: int,
                       momentum: int) -> np.ndarray:
    matrix = sector_matrix(J, Delta, h, N, momentum)
    residual = _blocked_hermiticity_residual(matrix)
    if residual > 1e-10:
        raise RuntimeError(f"non-Hermitian momentum block: residual={residual}")
    return _inplace_eigvalsh(matrix)


def free_energy(T: float, J: float, Delta: float, h: float, N: int,
                return_details: bool = False, progress_callback=None):
    """Exact finite-ring free energy from all translation sectors."""
    if T <= 0 or N < 3:
        raise ValueError("require T>0, N>=3")
    if h == 0.0:
        from ft_tc_ed import classical_periodic_free_energy
        value = classical_periodic_free_energy(T, J, Delta, N)
        if return_details:
            return value, {"method": "classical_enumeration", "sectors": []}
        return value

    data = translation_data(N)
    energies = _representative_energies(J, Delta, N)
    dimensions = sector_dimensions(N)
    sectors = []
    log_partition = -math.inf
    covered_dimension = 0
    for momentum in range(N // 2 + 1):
        multiplicity = 1 if momentum == 0 or 2 * momentum == N else 2
        started = time.perf_counter()
        matrix = sector_matrix(J, Delta, h, N, momentum, energies)
        residual = _blocked_hermiticity_residual(matrix)
        if residual > 1e-10:
            raise RuntimeError(
                f"non-Hermitian momentum block {momentum}: residual={residual}")
        eigenvalues = _inplace_eigvalsh(matrix)
        sector_log_partition = float(np.logaddexp.reduce(-eigenvalues / T))
        log_partition = float(np.logaddexp(
            log_partition, sector_log_partition + math.log(multiplicity)))
        covered_dimension += multiplicity * eigenvalues.size
        sectors.append({
            "momentum": momentum,
            "multiplicity": multiplicity,
            "dimension": int(eigenvalues.size),
            "matrix_bytes": int(matrix.nbytes),
            "hermiticity_residual": residual,
            "elapsed_seconds": time.perf_counter() - started,
        })
        if progress_callback is not None:
            progress_callback(dict(sectors[-1]))
        del matrix, eigenvalues
    if covered_dimension != 1 << N:
        raise RuntimeError(
            f"covered dimension {covered_dimension} != Hilbert dimension {1 << N}")
    value = -T * log_partition / N
    if not return_details:
        return value
    return value, {
        "method": "complete_translation_sector_spectrum",
        "hilbert_dimension": 1 << N,
        "number_of_translation_orbits": int(data["representatives"].size),
        "sector_dimensions": dimensions,
        "covered_dimension_with_conjugate_multiplicity": covered_dimension,
        "sectors_diagonalized": sectors,
        "max_sector_dimension": max(dimensions),
        "max_sector_matrix_bytes": max(row["matrix_bytes"] for row in sectors),
    }
