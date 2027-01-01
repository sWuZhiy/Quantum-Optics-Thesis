"""N=12 fallback. Symmetric MRRR or QR solver, chunked non-BLAS reductions."""
import argparse
import faulthandler
import hashlib
import json
import os
from pathlib import Path
import sys
import time

if __name__ == "__main__":
    faulthandler.enable(file=sys.stderr, all_threads=True)
    for option in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                   "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[option] = "1"
    print("faulthandler enabled, coretype", os.environ.get("OPENBLAS_CORETYPE"), flush=True)

import numpy as np
from scipy.linalg import eigh
import ft_tc_deep_light12 as large
from ft_tc_deep_light import Spectrum, CASES, require, J


class SafeSpectrum(Spectrum):
    def trace(self, weights):
        half = self.L//2
        blocks = np.einsum("...k,kabc->...abc", weights, self.reduced, optimize=False)
        result = np.zeros((*weights.shape[:-1], self.L, self.L))
        for p in (0, 1):
            result[..., p::2, p::2] = blocks[..., p, :, :].reshape(*weights.shape[:-1], half, half)
        return result


def safe_spectrum(n, delta, g, levels, driver="evr", chunk=128, verbose=True):
    def log(*items):
        if verbose:
            print(*items, flush=True)
    if levels < 4 or levels % 2 or driver not in ("ev", "evr") or chunk < 1:
        raise ValueError("invalid reduction settings")
    groups = large.standing_sectors(n)
    count = sum(sum(x.shape) for _, _, x in groups)*levels
    e, norm, y, z, interaction, edge = np.zeros((6, count))
    mult = np.zeros(count, dtype=int)
    reduced = np.zeros((count, 2, levels//2, levels//2))
    offset = 0
    for idx, (m, spin, x) in enumerate(groups):
        # Each standing-wave basis vector belongs to a single dihedral orbit.
        spin_diag = [J*b.diagonal()+delta*u.diagonal()/2 for b, u in spin]
        for parity in (0, 1):
            start = time.perf_counter()
            dims = [x.shape[(j+parity)%2] for j in range(levels)]
            starts = np.cumsum([0]+dims)
            size = int(starts[-1])
            log("build", levels, idx+1, "/", len(groups), "parity", parity, "dim", size)
            h = np.zeros((size, size), order="F")
            diagonal = np.concatenate([spin_diag[(j+parity)%2]+j for j in range(levels)])
            np.fill_diagonal(h, diagonal)
            for j in range(1, levels):
                i, k, l = starts[j-1:j+2]
                link = g*np.sqrt(j/n)*(x if (j+parity)%2 == 0 else x.T)
                h[k:l, i:k] = link
            top_a, top_b = np.nonzero(link)
            top_x = link[top_a, top_b]
            top_a = top_a+k
            top_b = top_b+i
            log("eigh", driver, levels, idx+1, parity, size)
            vals, v = eigh(h, lower=True, driver=driver, overwrite_a=False, check_finite=True)
            del h
            log("reduce", levels, idx+1, parity, "eigh seconds", time.perf_counter()-start)
            block = slice(offset, offset+size)
            e[block], mult[block] = vals, m
            for begin in range(0, size, chunk):
                end = min(begin+chunk, size)
                out = slice(offset+begin, offset+end)
                a = np.ascontiguousarray(v[:, begin:end].T)
                # The coupling contains every off-diagonal matrix element.
                interaction[out] = vals[begin:end]-np.einsum("ij,j,ij->i", a, diagonal, a)
                edge[out] = 2*np.einsum("ij,j,ij->i", a[:, top_a], top_x, a[:, top_b])
                for p in (0, 1):
                    if not dims[p]:
                        continue
                    j = np.arange(p, levels, 2)
                    u = np.ascontiguousarray(np.stack([a[:, starts[l]:starts[l+1]] for l in j], axis=1))
                    r = np.einsum("eps,eqs->epq", u, u, optimize=False)
                    reduced[out, p] = r
                    diag = np.diagonal(r, axis1=1, axis2=2)
                    norm[out] += diag.sum(axis=1)
                    y[out] += (diag*j).sum(axis=1)/n
                    off = np.diagonal(r, offset=1, axis1=1, axis2=2)
                    z[out] += (off*np.sqrt(j[1:]*(j[1:]-1))).sum(axis=1)/n
            del a, v
            offset += size
            log("done", levels, idx+1, parity, "rows", offset, "seconds", time.perf_counter()-start)
    require(offset == count and mult.sum() == levels*(1 << n), "all eigenstates")
    require(np.max(abs(norm-1)) < 1e-11, "all partial traces")
    force = -interaction/(2*n)
    boundary = levels*edge/(4*n)
    residual = float(np.max(abs(z-force-boundary)))
    log("virial residual", residual)
    require(residual < 1e-10, "truncated virial identity")
    return SafeSpectrum(n, levels, e, mult, reduced,
                        np.column_stack((y, z, e/n, force, boundary)), residual)


def run(delta, station, base, driver):
    original = large.extended_spectrum
    try:
        def provider(n, d, g, levels):
            return safe_spectrum(n, d, g, levels, driver=driver)
        large.extended_spectrum = provider
        result = large.run(delta, station, base)
    finally:
        large.extended_spectrum = original
    result["hashes"]["code/src/"+Path(__file__).name] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result["solver"] = driver
    result["chunk"] = 128
    result["OPENBLAS_CORETYPE"] = os.environ.get("OPENBLAS_CORETYPE")
    result["run"] = ("python ft_tc_deep_light12_safe.py --driver "+driver+" --delta "+delta+
                     " --station "+station+" --base "+base+" --output <path>")
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--delta", required=True, choices=list(CASES))
    cli.add_argument("--station", required=True, choices=("P", "Q"))
    cli.add_argument("--base", required=True)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--driver", choices=("evr", "ev"), default="evr")
    args = cli.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = run(args.delta, args.station, args.base, args.driver)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    print("Fock check", result["passed"], result["rows"][0]["compare"], flush=True)
    if not result["passed"]:
        raise ArithmeticError("Inspect Fock extrapolation. Result saved.")
