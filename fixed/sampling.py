"""Finite observation bounds for signed current records from a single ring.

All graph constructions and error comparisons are rational. The stationary
laws refer to a fixed observation window, with state labels aligned before
projecting to the signed record. See the companion paper on observation time.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as R
from io import StringIO
import csv
from math import prod
from pathlib import Path

import kinetics
from cycle import ratios
from generator import count, solve
from rational_plan import common
from realize import check, rational

Q = R(1, 9)
S = R(49, 4)
BASE = R(12, 25)
OFFSET = R(49, 100)
CAP = 11000
ORDER = (3, S, 100)
FILE = Path(__file__).resolve().parent / "data" / "observation-pairs.csv"


def flux(u):
    u = rational(u)
    return (u, u, Q / u**2)


def stationary(graph):
    n, edges = graph
    H = [[R(0)] * n for _ in range(n)]
    for i, j, r, _ in edges:
        H[i][i] -= r
        H[j][i] += r
    p = solve([*H[:-1], [R(1)] * n], [0] * (n - 1) + [1])
    check(min(p) > 0 and sum(p) == 1, "stationary probability")
    check(all(not sum(x * y for x, y in zip(row, p, strict=True)) for row in H), "balance")
    return tuple(p)


def six(u=BASE):
    return kinetics.star_plan(flux(u), order=3)


def fourth(graph):
    return ratios(count(*graph, 4))[-1]


def seven(T, u=BASE, K=100):
    """At K=100 the longest leaf time is exactly T.

    When K changes, the low time a stays fixed. The slow time is affine
    in K. Only the last site has two leaves. Use T sufficiently large.
    """
    T, K = rational(T), rational(K)
    qs = flux(u)
    _, m, s, h = common(qs, ORDER)
    x = s / m
    if T <= x:
        raise ValueError("Increase the time bound")
    excess = 3 * (h - s * x)
    a = x - excess / (m * (T - x))
    b = x + (excess + 3 * (K - 100) / 8) / (m * (x - a))
    if not 0 < a < x < b <= T:
        raise ValueError("Increase T or choose an interior fourth observation up to 100")
    w = (s - a * m) / (b * (b - a))
    z = (b * m - s) / (a * (b - a))
    if not min(w, z, 1 - w - z) > 0:
        raise ValueError("Increase the time bound for positive root mass")
    g = kinetics.make_star(qs, [[(m / x, x)], [(m / x, x)], [(z, a), (w, b)]])
    if kinetics.peak(g) > CAP:
        raise ValueError("Increase the time bound to meet the escape ceiling")
    return g


def examples(T):
    base, other = six(), six(OFFSET)
    return {"A6": base, "A7": seven(T), "B6": other, "B7": seven(T, BASE, fourth(other))}


@dataclass(frozen=True)
class EntropyBound:
    initial: R
    rate: R

    def divergence(self, time):
        t = rational(time)
        if t < 0:
            raise ValueError("Use a nonnegative duration")
        return self.initial + t * self.rate

    def tv_below(self, time, eps):
        """A rigorous sufficient test for total variation < eps."""
        eps = rational(eps)
        if eps <= 0:
            raise ValueError("Use a positive tolerance")
        return self.divergence(time) < 2 * eps**2


def entropy(first, second):
    """Upper bounds on the initial and dynamic terms of relative entropy.

    Compare the *full* chains in this direction. Absent states in the
    first graph have zero mass. The second graph contains every first
    channel with its original labels, including the counter increments.
    """
    n, e = first
    m, f = second
    if n > m:
        raise ValueError("Embed the first graph in the second")
    e, f = tuple(e), tuple(f)
    p = stationary((n, e)) + (R(0),) * (m - n)
    q = stationary((m, f))
    r = {(i, j, t): v for i, j, v, t in e}
    s = {(i, j, t): v for i, j, v, t in f}
    if len(s) != len(f) or len(r) != len(e) or not r.keys() <= s.keys():
        raise ValueError("Need distinct channels and nested supports")
    init = sum((a - b) ** 2 / b for a, b in zip(p, q, strict=True))
    rate = sum(p[h[0]] * (r.get(h, 0) - v) ** 2 / v for h, v in s.items())
    return EntropyBound(init, rate)


def rates_text(T):
    out = StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        ["example", "source", "destination", "increment", "rate_numerator", "rate_denominator"]
    )
    for code, (_, edges) in examples(T).items():
        for i, j, r, t in sorted(edges):
            w.writerow([code, i, j, t, r.numerator, r.denominator])
    return out.getvalue()


def verify_graph(g, T, expected):
    n, e = g
    rates = {(i, j): v for i, j, v, t in e}
    check(
        len(rates) == len(e) == 2 * n
        and all(v > 0 and (j, i) in rates for (i, j), v in rates.items()),
        "positive channels",
    )
    check(
        prod(rates[(j + 1) % 3, j] / rates[j, (j + 1) % 3] for j in range(3)) == Q,
        "fixed affinity",
    )
    check(count(*g, 4) == (1, 3, S, 3 * expected), "observations")
    check(kinetics.peak(g) < CAP, "escape ceiling")
    leaves = [(j, 1 / r) for i, j, r, t in e if i >= 3]
    check(len(leaves) == n - 3 and all(j < 3 and x <= T for j, x in leaves), "return times")
    if expected == 100:
        check(max(x for j, x in leaves) == T, "exact time bound")


def compare(T, report=False):
    T = rational(T)
    models = examples(T)
    k0 = fourth(models["A6"])
    k1 = fourth(models["B6"])
    check(
        R("22.74183") < k0 < R("22.74184") < R("22.742") < k1 < R("22.74201"),
        "reference fourth ratios",
    )
    for code, y in zip(models, (k0, 100, k1, k1), strict=True):
        verify_graph(models[code], T, y)
    a = entropy(models["A6"], models["A7"])
    b = entropy(models["A7"], models["B7"])
    if report:
        print("Maximum mean return", T)
        print("K(A6), K(B6)=K(B7), K(A7)", float(k0), float(k1), 100)
        for name, g in models.items():
            print(name, "peak", float(kinetics.peak(g)))
        for name, bd in (("A6 vs A7", a), ("A7 vs B7", b)):
            print(name, "entropy bounded by", float(bd.initial), "+ time times", float(bd.rate))
    return a, b


def table():
    text = FILE.read_text(encoding="utf-8")
    T = 10**12
    check(rates_text(T) == text, "sampling CSV")
    models = {a: [] for a in ("A6", "A7", "B6", "B7")}
    for code, *vals in list(csv.reader(StringIO(text)))[1:]:
        i, j, t, a, b = map(int, vals)
        models[code].append((i, j, R(a, b), t))
    models = {code: (int(code[1]), edges) for code, edges in models.items()}
    y0, y1 = fourth(six()), fourth(six(OFFSET))
    for code, y in zip(models, (y0, 100, y1, y1), strict=True):
        verify_graph(models[code], T, y)
    a = entropy(models["A6"], models["A7"])
    b = entropy(models["A7"], models["B7"])
    check((a, b) == compare(T), "entropy replay")
    check(a.initial < R("2.79e-19") and a.rate < R("2.92e-15"), "fast null constants")
    check(b.initial < R("1.91e-24") and b.rate < R("6.06e-28"), "composite null constants")
    check(a.tv_below(10**10, ".008") and b.tv_below(10**22, ".004"), "finite tests")
    print("Two finite-duration TV bounds verified from the printed rates")


def audit(extended=False):
    table()
    for j in (8, 9, 10, 11, 12, 13, 14, 15, 16, 18) if extended else (9, 12, 15):
        T = 10**j
        a, b = compare(T)
        check(R("2.91e9") < a.rate * T**2 < R("2.92e9"), "quadratic comparison")
        check(R("6e20") < b.rate * T**4 < R("6.1e20"), "quartic comparison")
        check(a.initial * T**2 < 280000 and b.initial * T**3 < 2 * 10**12, "initial laws")
    print("Exact time exponents checked on rational examples up to", T)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the table at T=10^12")
    parser.add_argument(
        "--time-bound",
        default="1000000000000",
        help="a sufficiently large upper bound on the mean tree return time",
    )
    args = parser.parse_args()
    if args.write:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_text(rates_text(10**12), encoding="utf-8", newline="\n")
    audit(True)
    try:
        compare(args.time_bound, True)
    except ValueError as exc:
        parser.error(str(exc))
