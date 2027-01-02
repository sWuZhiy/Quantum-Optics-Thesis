"""Check and sharpen the old finite-field Fredholm remainder using rationals.

The sign and retained-polynomial bounds are inputs. This check deliberately
does not import the fixed-point arithmetic or the old determinant evaluator.
All reported decimal bounds are rounded in the indicated direction.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path
import platform


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / "results/runs/2027-01-02-ft-tc-crossing"
FOLD = OLD.parent / "2027-01-01-ft-tc-scaleup/field/fold.json"
BASE = "ca03378e5086206ef07757d3a488561c06e707fc"
PIVOT = (F(".056023"), F(".056025"))
XMAX = F("1.07")
GRID = 10**5


def check(condition, what):
    if not condition:
        raise ArithmeticError(what)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(path):
    value = json.loads(path.read_bytes())
    check(value["passed"] is True, path)
    for key, sha in value["hashes"].items():
        check(digest(ROOT / key) == sha, key)
    return value


def pair(value):
    a, b = map(F, value)
    check(a <= b, "reversed endpoints")
    return a, b


def directed(x, digits=18, *, upper):
    check(x >= 0, "nonnegative bounds")
    n = 10**digits
    k = -(-x*n // 1) if upper else x*n // 1
    return f"{k // n}.{k % n:0{digits}d}"


def ceil5(x):
    return F(-(-x*GRID // 1), GRID)


def floor5(x):
    return F(x*GRID // 1, GRID)


def tail(x, k):
    """Positive series from order k. The largest ratio is x/(k+1)."""
    x = F(x)
    check(0 <= x < k+1, "tail ratio")
    return x**k / factorial(k) / (1-x/(k+1))


def exp_up(x, degree=48):
    x = F(x)
    check(0 <= x < degree+2, "exponential range")
    z = F(1)
    for k in range(degree, 0, -1):
        z = 1+z*x/k
    return z+tail(x, degree+1)


def precision(raw_bound):
    """Budget for the two coefficient tables in units of unscaled entries."""
    def rounding(a, ceiling):
        # Include a final division rounded down on the finer 10^-60 grid.
        return F(((2*a+1)*(ceiling+1)+(a+1)**2)*(1+2*a), 10**30) + F(1, 10**60)

    first = rounding(64, 10**8) + 2200*tail(F("10.5"), 60)
    second = rounding(48, 10**10)
    check(first < F("1e-15") and second < F("1e-14"), "rounding budget")
    # Worst coefficient, value or first derivative, over the guard boxes.
    limiting = max(F(10*2**n*n**(2*k), factorial(2*k))
                   for n in range(1, 6) for k in range(14))
    omitted = limiting*tail(F("7.3"), 48)
    check(second+omitted <= raw_bound, "raw guard budget")
    return dict(sign_used_upper=directed(first, 25, upper=True),
                guard_rounding_upper=directed(second, 25, upper=True),
                guard_exponential_upper=directed(omitted, 25, upper=True))


def check_cover(sign, guard, fold):
    """Verify every segment and identify exactly the pivot used in both tables."""
    rows = sign["segments"]
    expected = [-1]*327 + [0] + [1]*363
    check(sign["depth"] == 64 and [r["sign"] for r in rows] == expected, "sign pattern")
    check(len(guard["segments"]) == 364, "guard count")
    check(pair(sign["range"]) == (0, F(".44")), "field range")
    edge = F(0)
    for r in rows:
        l, h = pair(r["z"])
        a, b = pair(r["t"])
        check(edge == l < h and F("2.5") <= a <= b <= 5, "sign cover")
        edge = h
        if r["sign"] == 0:
            check((l, h) == PIVOT and pair(r["slope"])[0] > 0, "pivot derivative")
            dl, dh = pair(fold["delta"])
            tl, th = pair(fold["T"])
            check(l < dl/F(".8") <= dh/F(".8") < h and
                  a <= F(".8")/th <= F(".8")/tl <= b, "root containment")
        else:
            lo, hi = pair(r["bound"])
            check((hi < 0 if r["sign"] < 0 else lo > 0), "quartic sign")
    check(edge == F(".55"), "right endpoint")
    for r, g in zip(rows[327:], guard["segments"], strict=True):
        check((r["z"], r["t"]) == (g["z"], g["t"]), "guard mismatch")
        t = pair(g["t"])[1]
        check(t <= 4 and t*(1+2*pair(g["z"])[1]) <= F("5.84"), "series domain")


@lru_cache(None)
def cosh_coefficient(n, k):
    """Coefficient of y^k in cosh(sqrt(y))**n."""
    return F(sum(comb(n, j)*(n-2*j)**(2*k) for j in range(n+1)),
             2**n*factorial(2*k))


def gram(n, t):
    """Real paths, odd n. The squared sum of signs at each time is >= 1."""
    check(n > 0 and n % 2 == 1 and 0 <= t <= 4, "odd real Gram domain")
    if n == 1:
        return F(1)
    q = 1/exp_up(F(t)*(n+1)/(4*n))
    return (1-q)**(n-1)*(1+(n-1)*q)


def omitted(u, p, x, t=None):
    """Bound the odd terms omitted from the polynomial, after division by X^3."""
    check(F(".234") <= u <= F(".5") and 1 <= p <= F("1.70")
          and 1 <= 4*u*x and x <= XMAX, "trace and cutoff")
    y = x/u
    total = F(0)
    for n in (1, 3, 5):
        ratio = n*n*y/(29*30)
        check(0 <= ratio < 1, "field ratio")
        z = (5-n)*x
        a = cosh_coefficient(n, 14)*y**14*exp_up(z, 96 if t is None else 48)/(1-ratio)
        b = sum(cosh_coefficient(n, k)*y**k*tail(z, 28-k) for k in range(14))
        factor = F(1) if t is None else gram(n, t)
        total += p**n*factor*(a+b)/factorial(n)
    return total/x**3


def review():
    refs = (OLD/"locus/sign.json", OLD/"locus/guard.json", FOLD)
    sign, guard, fold = map(load, refs)
    check_cover(sign, guard, fold)
    budget = precision(pair(guard["raw_error"])[1])
    old, upper = pair(guard["cubic_remainder"])
    check(old == upper and omitted(F(".234"), F("1.70"), XMAX) <= old, "old subtraction")
    # exp(-X) p1 < 7 by cosh(a) <= (exp(a)+1)/2, splitting at X=.6.
    check(F("1.70")*(exp_up(F("1.61"))+1)/2 < 7 and
          F("1.70")*(exp_up(F("2.14"))+1)/2 < 7*(1+F(".6")) and
          F("1.61")**2*F(".234") >= F(".6") and
          F("2.14")**2*F(".234") >= XMAX, "odd truncation")

    rows = []
    worst = F(0)
    minimum = F(1)
    for row in guard["segments"]:
        u = floor5(F(row["ratio"]))
        p = ceil5(F(row["trace"]))
        t = ceil5(pair(row["t"])[1])
        x = ceil5(1/(4*u))
        error = omitted(u, p, x, t)
        previous = F(row["margin"])
        margin = previous + old - error
        check(0 < previous and 0 <= error < old, "improvement")
        worst = max(worst, error)
        minimum = min(minimum, margin)
        rows.append(dict(z=row["z"], X_max=directed(x, 5, upper=True),
                         tail_upper=directed(error, upper=True),
                         cubic_lower=directed(margin, upper=False)))
    energy = minimum/(5*exp_up(5*XMAX))
    check(worst < F(".0000625") and minimum > F(".0648555")
          and energy > F(".0000615"), "uniform bounds")
    return dict(base=BASE, seed=None, python=platform.python_version(), J="-0.2", omega="1",
                hashes={p.relative_to(ROOT).as_posix():digest(p)
                        for p in (*refs, Path(__file__).resolve())},
                passed=True, rows=rows, grid=GRID, precision=budget,
                previous_tail=guard["cubic_remainder"][0],
                max_tail_upper=directed(worst, upper=True),
                minimum_cubic_lower=directed(minimum, upper=False),
                energy_factor_lower=directed(energy, upper=False),
                scope="Only the F>=0 stationary threshold segment. Reuses the archived "
                      "retained-polynomial margins. D >= energy_factor * min(X,1/2)^3.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    target = parser.parse_args().output
    report = review()
    target.parent.mkdir(exist_ok=True, parents=True)
    with target.open("x", encoding="ascii", newline="\n") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print(len(report["rows"]), report["max_tail_upper"],
          report["minimum_cubic_lower"], report["energy_factor_lower"])
