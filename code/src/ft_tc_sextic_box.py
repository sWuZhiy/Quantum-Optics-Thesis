"""Outward enclosures for infinite-chain a2, a4 and a6 at J=-1/5.

H_s = J sum zz + Delta/2 sum z + h/2 sum x, kB=hbar=1.  The parameters
of the box are temperature and longitudinal field.  All kernels and the
Markov-chain perturbation below use only scaled integers and intervals.
See manuscript/theory/finite-t-sextic-analytic.md, sections 5 and 6.
"""
from collections import Counter
from itertools import permutations

from ft_tc_enclosure import I, ONE, S, kernel_factory


def _classes(word):
    """Count returned paths by the multiset of their intermediate masks."""
    classes = Counter()
    for order in set(permutations(word)):
        mask = 0
        nodes = [mask]
        for site in order:
            mask ^= 1 << site
            nodes.append(mask)
        if mask:
            raise ValueError("path did not close")
        classes[tuple(sorted(nodes))] += 1
    return tuple(sorted(classes.items()))


K22 = _classes((0, 0, 1, 1))
K42 = _classes((0, 0, 0, 0, 1, 1))
K222 = _classes((0, 0, 1, 1, 2, 2))
J = -S//5


def _gap(window, mask):
    """Compute the energy shift by counting bonds cut by the flip set."""
    flipped = (False, bool(mask & 1), bool(mask & 2), bool(mask & 4), False)
    cut_sum = sum(window[k]*window[k+1] for k in range(4)
                  if flipped[k] != flipped[k+1])
    return -2*J*cut_sum, -sum(s for s, f in zip(window, flipped) if f)


def _weights(kernel, window):
    """Three coefficients of exp(A*t+B*t^2+C*t^3), t=h^2."""
    z, a, b, ab, c, ac, bc, abc = (_gap(window, i) for i in range(8))

    def paths(classes, energies):
        return sum(count*kernel(*(energies[i] for i in masks))
                   for masks, count in classes)

    pa, pb, pc = (kernel(z, g, z) for g in (a, b, c))
    qa, qb = (kernel(z, g, z, g, z) for g in (a, b))
    ra = kernel(z, a, z, a, z, a, z)
    eab = paths(K22, (z, a, b, ab)) - pa*pb
    ebc = paths(K22, (z, b, c, bc)) - pb*pc
    lab = paths(K42, (z, a, b, ab)) - qa*pb
    lba = paths(K42, (z, b, a, ab)) - qb*pa
    u = paths(K222, (z, a, b, ab, c, ac, bc, abc)) - pa*pb*pc - eab*pc - ebc*pa
    # Cancel repeated terms algebraically before enclosing the powers of t.
    # B+A^2/2=(qa+eab)/16 and C+A*B+A^3/6=(ra+lab+lba-pb*eab+u)/64.
    return pa/4, (qa+eab)/16, (ra+lab+lba-pb*eab+u)/64


def _markov(beta, delta):
    """Perron similarity of the zero-field nearest-neighbour matrix."""
    u, v = ((-beta*(I(J)+s*delta/2)).exp() for s in (-1, 1))
    w = (beta*I(J)).exp()
    lam = (u+v+((u-v)*(u-v)+4*w*w).sqrt())/2
    # Avoid subtracting almost equal numbers using
    # (lam-u)(lam-v)=w^2.  The spin order is -1, +1.
    if delta.lo >= 0:
        p01, p10 = w*w/(lam*(lam-v)), 1-v/lam
    else:
        p01, p10 = 1-u/lam, w*w/(lam*(lam-u))
    gap = p01+p10
    p = ((1-p01, p01), (p10, 1-p10))
    if any(x.lo <= 0 for row in p for x in row):
        raise ArithmeticError("subdivide the box to resolve Markov weights")
    return p, (p10/gap, p01/gap), gap


def _history(k):
    """Four consecutive spins, oldest in the high bit, newest in the low bit."""
    return tuple((k >> j) & 1 for j in (3, 2, 1, 0))


def _matvec(rows, vec):
    # From history abcd the only transitions are to bcd0 or bcd1.
    return [left*vec[2*(i & 7)] + right*vec[2*(i & 7)+1]
            for i, (left, right) in enumerate(rows)]


def _resolvent(p, gap, rhs):
    """Apply (1-P)^(-1) to the exact, stationary-mean-zero right side.

    P^3 rhs depends only on the last spin.  On this two-state, centred
    subspace P has eigenvalue 1-gap, so the tail sums to P^3 rhs/gap.
    """
    y1 = _matvec(p, rhs)
    y2 = _matvec(p, y1)
    y3 = _matvec(p, y2)
    return [a+b+c+d/gap for a, b, c, d in zip(rhs, y1, y2, y3)]


def sextic_box(temp: I, delta: I) -> dict[str, I]:
    """Return enclosures of the matter free-energy coefficients at h=0."""
    if temp.lo <= 0:
        raise ValueError("temperature must be positive")
    beta = temp.inv()
    kernel = kernel_factory(beta, delta, "value")
    p, pi, gap = _markov(beta, delta)
    # The similarity uses the right eigenvector of the original 2x2
    # transfer on the last spin. Divide all four matrices by lambda(0).
    stationary, p0, p1, p2, p3 = [], [], [], [], []
    for i in range(16):
        bits = _history(i)
        l, s, t, r = bits
        stationary.append(pi[l]*p[l][s]*p[s][t]*p[t][r])
        p0.append(p[r])
        spins = tuple(2*x-1 for x in bits)
        factors = [_weights(kernel, spins+(u,)) for u in (-1, 1)]
        for k, mat in enumerate((p1, p2, p3)):
            mat.append(tuple(p[r][j]*factors[j][k] for j in (0, 1)))

    def mean(v):
        return sum(x*y for x, y in zip(stationary, v))

    def solve(rhs):
        vec = _resolvent(p0, gap, rhs)
        if mean(rhs).sign() or mean(vec).sign():
            raise ArithmeticError("Perron gauge failed")
        if any((x-y-z).sign() for x, y, z in zip(vec, _matvec(p0, vec), rhs)):
            raise ArithmeticError("resolvent residual excludes zero")
        return vec

    ones = [ONE]*16
    v1 = _matvec(p1, ones)
    l1 = mean(v1)
    r1 = solve([x-l1 for x in v1])
    v2 = [x+y for x, y in zip(_matvec(p2, ones), _matvec(p1, r1))]
    l2 = mean(v2)
    r2 = solve([x-l1*y-l2 for x, y in zip(v2, r1)])
    l3 = mean([x+y+z for x, y, z in zip(_matvec(p3, ones), _matvec(p2, r1),
                                         _matvec(p1, r2))])
    return dict(a2=-temp*l1, a4=-temp*(l2-l1*l1/2),
                a6=-temp*(l3-l1*l2+l1*l1*l1/3))
