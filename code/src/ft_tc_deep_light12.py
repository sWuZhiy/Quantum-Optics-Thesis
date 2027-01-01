"""Optional one-station N=12 run. Put three source files in one directory."""
import argparse
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import time

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy
from scipy.sparse import coo_matrix

import ft_tc_deep_light as sweep
import ft_tc_low_photon as photon


@lru_cache(maxsize=2)
def standing_sectors(n):
    """Sparse, real orbit harmonics projected directly onto a reflection sign.

    Independent of the small-ring routine which diagonalizes the reflection
    operator. The output matches the same (multiplicity, spin terms, X) API.
    """
    if not 3 <= n <= 12:
        raise ValueError("use 3 to 12 spins")
    d = 1 << n
    states = np.arange(d)
    rot = ((states << 1) % d) | (states >> (n-1))
    rev = np.array([int(f"{j:0{n}b}"[::-1], 2) for j in range(d)])
    pop = np.array([j.bit_count() for j in range(d)])
    bonds = n-2*pop[states ^ rot]
    # One representative per joint translation-reflection orbit.
    pending = np.ones(d, dtype=bool)
    orbits = []
    for site in states:
        if not pending[site]:
            continue
        row = []
        j = site
        while pending[j]:
            row.append(j)
            pending[j] = False
            j = rot[j]
        reflected = rev[row]
        pending[reflected] = False
        shift = row.index(rev[site]) if rev[site] in row else None
        orbits.append((np.array(row), reflected, shift))

    def basis(k, sign, parity):
        rows, cols, data = [], [], []
        representatives = []
        paired = 2*k % n != 0

        def append(sites, values, rep):
            rows.extend(sites)
            cols.extend([len(representatives)]*len(sites))
            data.extend(values)
            representatives.append(rep)

        for row, reflected, shift in orbits:
            size = len(row)
            rep = row[0]
            if pop[rep] % 2 != parity or k*size % n:
                continue
            angle = 2*np.pi*k/n
            if shift is None:
                # Mirror-related distinct translation orbits.
                for fn in ((np.cos, np.sin) if paired else (np.cos,)):
                    amp = fn(angle*np.arange(size))*np.sqrt((2 if paired else 1)/(2*size))
                    append(np.r_[row, reflected], np.r_[amp, sign*amp], rep)
            elif paired:
                # Reflection within this orbit is l -> shift-l.
                angle_array = angle*(np.arange(size)-shift/2)
                fn = np.cos if sign > 0 else np.sin
                append(row, fn(angle_array)*np.sqrt(2/size), rep)
            elif (1 if k == 0 else (-1)**shift) == sign:
                append(row, np.cos(angle*np.arange(size))/np.sqrt(size), rep)
        width = len(representatives)
        q = coo_matrix((data, (rows, cols)), shape=(d, width)).tocsr()
        if width:
            photon.require(np.max(abs((q.T@q).toarray()-np.eye(width))) < 1e-12,
                           "orthonormal spin sectors")
            diff = q[rev]-q*sign
            photon.require(not diff.nnz or np.max(abs(diff.data)) < 1e-12, "mirror sign")
        spin = np.diag(bonds[representatives]), np.diag(2*pop[representatives]-n)
        return q, spin

    groups = []
    for k in range(n//2+1):
        paired = 2*k % n != 0
        for sign in ((1,) if paired else (1, -1)):
            u, up = basis(k, sign, 0)
            v, down = basis(k, sign, 1)
            if not (u.shape[1] or v.shape[1]):
                continue
            x = (u.T@sum(v[states ^ (1 << j)] for j in range(n))).toarray()
            groups.append((2 if paired else 1, (up, down), x))
    photon.require(sum(m*sum(x.shape) for m, _, x in groups) == d, "all spin states")
    return groups


def plan(n=12):
    sectors = standing_sectors(n)
    dims = [sum(x.shape) for _, _, x in sectors]
    largest = max(dims)*sweep.CUTS[-1]//2
    count = sum(dims)*sweep.CUTS[-1]
    return dict(spin_sector_widths=dims, multiplicity=[m for m, _, _ in sectors],
                largest_block=largest, photon_marginals=count,
                reduced_bytes=count*sweep.CUTS[-1]**2*4,
                one_matrix_bytes=largest*largest*8)


def extended_spectrum(n, delta, g, levels):
    # Use the original diagonalization and Gibbs functions unchanged. Restore
    # the small-ring provider on return, also when interrupted. Single process.
    provider = sweep.sectors
    try:
        sweep.sectors = standing_sectors
        return sweep.spectrum(n, delta, g, levels)
    finally:
        sweep.sectors = provider


def run(delta, station, base):
    t0 = time.perf_counter()
    g, t, p, q = sweep.CASES[delta][station]
    print("N=12", delta, station, "plan", plan(), flush=True)
    history = []
    previous = None
    for levels in sweep.CUTS:
        print("diagonalizing", levels, flush=True)
        s = extended_spectrum(12, float(delta), g, levels)
        print("all eigenstates", int(sum(s.multiplicity)), "seconds", time.perf_counter()-t0, flush=True)
        row, rho = sweep.analyze(s, t, p, q, levels == sweep.CUTS[-1])
        del s
        if previous is not None:
            changes = [photon.distance(a, b) for a, b in zip(previous, rho)]
            compare = dict(max_trace_distance=max(changes), samples=len(changes))
            for key in ("data", "slopes", "orders_1_3_5", "false_match_h"):
                ratio = np.array(history[-1][key])/np.array(row[key])
                compare["max_relative_"+key] = float(np.max(abs(ratio-1)))
        previous = rho
        history.append(row)
        print("completed", levels, "seconds", time.perf_counter()-t0, flush=True)
    ok = (max(changes) < 1e-7 and row["max_top_two"] < 1e-15 and
          compare["max_relative_orders_1_3_5"] < 1e-5)
    result = dict(delta=delta, station=station, N=12, g=g, T=t, P=p, Q=q, compare=compare,
                  coarse=history[0], fine=history[-1])
    files = [Path(module.__file__) for module in (sweep, photon)]+[Path(__file__)]
    return dict(base=base, hashes={"code/src/"+f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                                  for f in files}, seed=None, python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, blas_limit=1,
                elapsed_seconds=time.perf_counter()-t0, passed=bool(ok), J=photon.J, omega=1,
                rows=[result], columns=sweep.NAMES, order=sweep.ORDER, degrees=[0, 1, 2, 3],
                noise_h=sweep.WINDOWS[2], dimensions=plan(),
                run="python ft_tc_deep_light12.py --delta "+delta+" --station "+station+
                    " --base "+base+" --output <path>",
                scope="Full finite N=12 Gibbs spectrum. P,Q are reference scales only.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--delta", required=True, choices=list(sweep.CASES))
    cli.add_argument("--station", required=True, choices=("P", "Q"))
    cli.add_argument("--base", required=True, help="base commit of supplied source files")
    cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.delta, args.station, args.base)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    print("Fock check", result["passed"], result["rows"][0]["compare"], flush=True)
    if not result["passed"]:
        raise ArithmeticError("Inspect Fock extrapolation. Result saved.")
