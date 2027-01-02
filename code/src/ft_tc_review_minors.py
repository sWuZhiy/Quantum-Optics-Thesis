"""All-basis integer spin walks and inverse Newton identities for the turn locus."""
import argparse
import hashlib
import json
from math import comb, factorial
from pathlib import Path
import platform
import subprocess
import zlib

ROOT = Path(__file__).resolve().parents[2]
PREV = ROOT / "results/runs/2027-01-02-ft-tc-crossing"
PACK = PREV / "minors/results/minors.z"
A, K, BITS = 48, 13, 336


def require(ok, why):
    if not ok:
        raise ValueError(why)


def provenance(*files):
    return dict(base=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                             text=True).strip(),
                python=platform.python_version(), seed=None, J="-0.2", omega="1",
                hashes={p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (Path(__file__).resolve(), *files)})


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="ascii", newline="\n") as dst:
        json.dump(data, dst, indent=2, ensure_ascii=True)
        dst.write("\n")


def diagonal(n):
    """One self bond for one site, two neighbour edges at n=2."""
    for s in range(1 << n):
        z = [1 if s & (1 << i) else -1 for i in range(n)]
        yield sum(x*z[i-1] for i,x in enumerate(z)), 2*sum(z)


def unpack(q, degree, bits):
    base = 1 << bits
    coeff = []
    for j in range(degree+1):
        q, r = divmod(q + base//2, base)
        x = r - base//2
        require(not (j % 2 and x), "longitudinal parity")
        if not j % 2:
            coeff.append(x)
    require(q == 0, "packing overflow")
    return coeff


def traces(n, amax=A, kmax=K, bits=BITS):
    """[s^a y^f] Tr(s*(ZZ+2*z*Z)+y*X)^(a+f), packed at z=2^bits."""
    size, width = 1 << n, 2*kmax+1
    require(size*(4*n)**(amax+2*kmax) < 1 << (bits-1), "packing budget")
    diag = list(diagonal(n))
    flips = [[s ^ (1 << i) for i in range(n)] for s in range(size)]
    out = [[0]*(kmax+1) for _ in range(amax+1)]
    for source in range(size):
        prev = [[0]*size for _ in range(width)]
        for a in range(amax+1):
            for f in range(width):
                if not a and not f:
                    prev[0][source] = 1
                else:
                    row, last = prev[f], prev[f-1] if f else None
                    for s, (bond, field) in enumerate(diag):
                        if (s ^ source).bit_count() % 2 != f % 2:
                            continue
                        x = row[s]
                        val = bond*x + ((field*x) << bits)
                        if last is not None:
                            for index in flips[s]:
                                val += last[index]
                        row[s] = val
                if f % 2 == 0:
                    out[a][f//2] += prev[f][source]
    return {(a, k): unpack(q, a, bits)
            for a, row in enumerate(out) for k, q in enumerate(row)}


def evaluate(coeff, z2):
    total = 0
    for x in reversed(coeff):
        total = x + total*z2
    return total


def decode(data, amax=A, kmax=K):
    require(data[0]==[[0, 0, 0, 1]], "unit minor")
    result = []
    for n, table in enumerate(data):
        poly = {}
        for a, k, j, b in table:
            require(0 <= a <= amax and max(0,n-2) <= k <= kmax and
                    0 <= j <= a and not j % 2 and b > 0, "support")
            row = poly.setdefault((a,k), [0]*(1+a//2))
            require(not row[j//2], "duplicate monomial")
            row[j//2] = b
        result.append(poly)
    return result


def verify_table(data, amax=A, kmax=K):
    """Recover the powers from the minors and check all polynomial identities."""
    polys = decode(data, amax, kmax)
    count = len(polys)-1
    require(1 <= count <= 5, "ring length")
    bins = [[comb(i+j, i) for j in range(amax+2*kmax+1)] for i in range(amax+2*kmax+1)]
    probes = list(range(amax//2+1))
    cache = [[{key: evaluate(c, z*z) for key, c in table.items()} for table in polys]
             for z in probes]
    powers = [[None] for _ in probes]
    counts = []
    for n in range(1, count+1):
        trace = traces(n, amax, kmax)
        for z, tables in zip(probes, cache, strict=True):
            calc = {key: (-1)**(n-1)*q for key,q in tables[n].items()}
            for r in range(1, n):
                w = (-1)**(n+r+1)*factorial(n-1)//factorial(n-r)
                for (a,k), b in tables[n-r].items():
                    if not b:
                        continue
                    choose = bins[a+2*k]
                    m = b*w
                    for i in range(amax-a+1):
                        for j in range(kmax-k+1):
                            h = (a+i,k+j)
                            calc[h] = calc.get(h,0) + m*choose[i+2*j]*powers[z][r][i,j]
            direct = {key:evaluate(c,z*z) for key,c in trace.items()}
            for key,v in direct.items():
                require(calc.get(key,0)==v*factorial(n-1), ("trace mismatch",n,z,key))
            powers[z].append(direct)
        counts.append(len(trace)*len(probes))
        print("ring", n, counts[-1], flush=True)
    return counts


def run():
    data = json.loads(zlib.decompress(PACK.read_bytes()))
    require(len(data)==6, "expected five minors")
    counts = verify_table(data)
    return dict(**provenance(PACK), passed=True, comparisons=counts,
                terms=[len(r) for r in data[1:]], A=A, K=K,
                z_nodes=list(range(1+A//2)), bits=BITS,
                scope="Exact coefficients of the archived minors only, no tail estimate.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    require(not args.output.exists(), "output exists")
    save(args.output, run())
