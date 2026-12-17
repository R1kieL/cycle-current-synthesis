"""Generate rounded graphs attaining the finite-prefix bounds in Theorem 4.

These numerical reconstructions are for replay and do not decide
feasibility. The exact witnesses use isolated roots, sign certificates
and the positive-operator construction in the text.
"""

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction as R
from math import prod
from io import StringIO
from pathlib import Path

import mpmath as mp
import sympy as sp
import balanced
import case_data
import unrestricted
from drive import small_plan
from invisible import C, list_at
from generator import count
from cycle import target
from realize import check

FILE = Path(__file__).resolve().parent / "data" / "short-fits.csv"
DIGITS = 68


def real(x):
    x = R(x)
    return mp.mpf(x.numerator) / x.denominator


def rounded(v):
    n = 10**DIGITS
    return R(int(mp.floor(n * v + mp.mpf(".5"))), n)


def choose(c, N, r, L):
    """Inverse series and a normalized rational continuation."""
    z = sp.Symbol("z")
    p = balanced.ratio_polynomials(c, L)
    if r:
        M = sp.Matrix([[p[i - j] for j in range(1, r + 1)] for i in range(N + 1, N + r + 1)])
        d = [sp.Integer(1), *list(M.inv() * sp.Matrix([-p[i] for i in range(N + 1, N + r + 1)]))]
    else:
        d = [sp.Integer(1)]
    D = sum(x * z**i for i, x in enumerate(d))
    A = sum(sum(d[j] * p[i - j] for j in range(min(i, r) + 1)) * z**i for i in range(N + 1))
    return (sp.Poly(f, z, domain=sp.QQ) for f in (A, D))


def selected_root(N, r, lo, hi):
    c = sp.Symbol("c")
    p = balanced.ratio_polynomials(c, N + r + 1)
    P = sp.Poly(
        sp.Matrix([[p[i - j] for j in range(r + 1)] for i in range(N + 1, N + r + 2)]).det(), c
    )
    a, b = map(sp.Rational, (lo, hi))
    check(P.count_roots(a, b) == 1 and P.eval(a) * P.eval(b) < 0, "drive bracket")
    while b - a > sp.Rational(1, 10**102):
        m = (a + b) / 2
        val = P.eval(m)
        if not val:
            return m
        if val * P.eval(a) < 0:
            b = m
        else:
            a = m
    return (a + b) / 2


def gap_rates(c, N, r, L, gaps):
    """Construct the Jacobi path by the endpoint cofactor formula."""
    H, D = choose(c, N, r, L)
    d = N - r - 1
    check(len(gaps) == d and D.degree() == r and H.degree() == N, "gap dimensions")
    z = sp.Symbol("z")
    G = sp.Poly(prod(z + t for t in gaps), z)
    k = real(D.LC() / H.LC())
    c0 = real(c)
    zeta = mp.sqrt(c0 * c0 - 1)
    tilt = (c0 + 1) / zeta
    mass = []
    for t in gaps:
        w = -k * real(H.eval(-t) / (D.eval(-t) * G.diff().eval(-t)))
        twice = k * zeta / abs(real(G.diff().eval(-t)))
        check(w > twice > 0, "strict chosen gap")
        mass.append((w + mp.sqrt(w * w - twice**2)) / 2)
    first = mp.sqrt(sum(mass))
    a = mp.matrix([mp.sqrt(q) / first for q in mass])
    T = mp.diag(gaps)
    J = mp.zeros(d)
    prev = mp.zeros(d, 1)
    for i in range(d):
        row = T * a
        J[i, i] = mp.fdot(a, row)
        if i + 1 == d:
            break
        v = row - J[i, i] * a
        if i:
            v -= J[i, i - 1] * prev
        J[i + 1, i] = J[i, i + 1] = -mp.norm(v)
        prev, a = a, v / J[i, i + 1]
    last = k * zeta / (2 * first * prod(-J[i, i + 1] for i in range(d - 1)))
    rhs = mp.zeros(d, 1)
    rhs[0] += first
    rhs[d - 1] += last * tilt
    vec = [mp.mpf(1), *list(mp.lu_solve(J, rhs))]
    coupling = [first, *[-J[i, i + 1] for i in range(d - 1)], last]
    edges = []
    for i, v in enumerate(coupling):
        j = (i + 1) % (d + 1)
        c = tilt if j == 0 else 1
        edges.extend(
            [
                (i, j, v * c * vec[j] / vec[i], int(j == 0)),
                (j, i, v * vec[i] / (c * vec[j]), -int(j == 0)),
            ]
        )
    intervals = D.intervals(eps=sp.Rational(1, 10**102))
    check(len(intervals) == r, "leaf poles")
    for i, ((a, b), m) in enumerate(intervals, d + 1):
        u = (a + b) / 2
        check(m == 1 and u < 0, "simple negative pole")
        v = k * real(H.eval(u) / (D.diff().eval(u) * G.eval(u) * u))
        edges.extend([(0, i, v, 0), (i, 0, real(-u), 0)])
    return tuple((i, j, rounded(v), b) for i, j, v, b in edges)


def fifth():
    """Numerical solution in the rigorously certified square."""
    p = [real(a) * 24 / 7 for a in balanced.series()[:6]]

    def coeff(h, x):
        u = [mp.mpf("2.5"), mp.mpf(".48"), -h, h * x, -h * x**2, h * x**3]
        den = [sum(u[i] * u[j - i] for i in range(j + 1)) - int(j == 0) for j in range(6)]
        v = []
        for j in range(6):
            v.append(
                (2 * (p[j] + u[j]) - sum(den[i] * v[j - i] for i in range(1, j + 1))) / den[0]
            )
        return v

    def eq(h, x):
        v = coeff(h, x)
        return v[2] * v[4] - v[3] ** 2, v[2] * v[5] - v[3] * v[4]

    center = mp.mpf(".004989478"), mp.mpf(".167853500")
    h, x = mp.findroot(eq, center, tol=mp.mpf("1e-105"))
    check(max(abs(h - center[0]), abs(x - center[1])) < mp.mpf("1e-8"), "certified square")
    v = coeff(h, x)
    u = (mp.mpf(".48"), h, x)
    rules = (u, u, (v[1], -v[2], -v[3] / v[2]))
    slope = [a - b / t for a, b, t in rules]
    w = (266, 74, 147)
    out = []
    for i, (_, b, t) in enumerate(rules):
        j = (i + 1) % 3
        amp = 7 if i == 0 else 1
        out.extend(
            [
                (i, j, amp * w[j] / (slope[i] * w[i]), int(i == 0)),
                (j, i, w[i] / (slope[j] * w[j] * amp), -int(i == 0)),
                (i, i + 3, b / (slope[i] * t**2), 0),
                (i + 3, i, 1 / t, 0),
            ]
        )
    return tuple((i, j, rounded(v), b) for i, j, v, b in out)


@dataclass(frozen=True)
class Example:
    model: str
    L: int
    N: int
    edges: tuple


def examples():
    fixed, free = "cycle-fixed", "cycle-free"
    c = sp.Rational(C)
    yield Example(fixed, 3, 3, gap_rates(c, 3, 0, 3, [8, 3]))
    yield Example(fixed, 4, 4, gap_rates(c, 4, 0, 4, [30, 8, 3]))
    yield Example(fixed, 5, 6, fifth())
    pair = small_plan(2, list_at(1, 2)[0], list_at(1, 2))
    yield Example(free, 2, 2, tuple(pair.edges()))
    for N, r, L, left, right, gaps in (
        (3, 0, 4, "1.04138824", "1.04138825", [8, 3]),
        (4, 1, 6, "1.03579321", "1.03579322", [8, 3]),
        (5, 2, 7, "1.02", "1.02", [8, 3]),
        (6, 2, 9, "1.020469784623", "1.020469784624", [30, 8, 3]),
    ):
        c = sp.Rational(left) if left == right else selected_root(N, r, left, right)
        yield Example(free, L, N, gap_rates(c, N, r, L, gaps))
    for F in (balanced.witness(), balanced.direct_witness()):
        yield Example(
            "one-drive-fixed" if F.L == 5 else "one-drive-free",
            F.L,
            5,
            unrestricted.approximate(F, DIGITS, balanced=True),
        )
    for n, L in ((3, 5), (4, 7), (5, 9), (5, 11)):
        yield Example("any", L, n, unrestricted.rounded(n, DIGITS, unique=L == 9))


def to_csv():
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        [
            "class",
            "through_order",
            "states",
            "source",
            "destination",
            "increment",
            "rate_numerator",
            "rate_denominator",
        ]
    )
    with mp.workdps(123):
        for case in examples():
            for i, j, v, b in sorted(case.edges):
                writer.writerow([case.model, case.L, case.N, i, j, b, v.numerator, v.denominator])
    return out.getvalue()


def check_rates(text):
    groups = {}
    for row in list(csv.reader(StringIO(text)))[1:]:
        name = row[0]
        L, n, i, j, b, a, q = map(int, row[1:])
        groups.setdefault((name, L, n), []).append((i, j, R(a, q), b))
    biggest = R(0)
    available = []
    next_change = R(1)
    for (name, L, n), edges in groups.items():
        rates = {(i, j, b): r for i, j, r, b in edges}
        check(
            len(rates) == len(edges)
            and min(rates.values()) > 0
            and all((j, i, -b) in rates for i, j, b in rates),
            "reciprocal rates",
        )
        check(sum(b == 1 for i, j, b in rates) == 1, "one marked pair")
        if name.startswith("cycle"):
            check(len(edges) == 2 * n, "single cycle")
        source, dest = next((i, j) for i, j, b in rates if b == 1)
        parallel = (source, dest, 0) in rates
        if name != "any":
            silent = {source: R(1)}
            queue = [source]
            while queue:
                i = queue.pop()
                for (a, b, mark), u in rates.items():
                    if mark or a != i:
                        continue
                    w = silent[i] * u / rates[b, a, 0]
                    if b in silent:
                        check(
                            abs(w / silent[b] - 1) < R(1, 10**58),
                            "balance after deleting the mark",
                        )
                    else:
                        silent[b] = w
                        queue.append(b)
            check(len(silent) == n, "connected silent graph")
            force = rates[source, dest, 1] / (silent[dest] * rates[dest, source, -1])
            check(
                force > 1 and (not name.endswith("fixed") or abs(force - 49) < R(1, 10**58)),
                "positive affinity and prescribed drive",
            )
        available.append((n, L, name, parallel))
        ref = target(list_at(1, L + 1))
        got = count(n, edges, L + 1)
        err = max(abs(x - y) for x, y in zip(ref[:-1], got[:-1], strict=True))
        next_change = min(next_change, abs(ref[-1] - got[-1]))
        check(err < R(1, 10**56), "rounded generator accuracy")
        biggest = max(biggest, err)
    check(len(groups) == 14 and next_change > R(6, 10**7), "example count and next cumulants")
    # Include the two exact graphs that reproduce the entire record.
    available.extend([(6, 13, "one-drive-fixed", False), (7, 13, "cycle-fixed", False)])
    for model, detector, values in case_data.FACTS:
        for parallel in (False, True):
            if (
                detector != "either"
                and (detector == "allowed") != parallel
                and model != "One cycle, free"
            ):
                continue
            for order, expected in enumerate(values, 2):
                if model == "One cycle, free" and order == 2 and not parallel:
                    expected = 3
                fits = [
                    n
                    for n, L, name, direct in available
                    if L >= order
                    and (parallel or not direct)
                    and (not model.startswith("One cycle") or name.startswith("cycle"))
                    and (not model.startswith("One drive") or name != "any")
                    and (not model.endswith("fixed") or name.endswith("fixed"))
                ]
                check(min(fits) == expected, ("rate coverage", model, parallel, order))
    print(len(groups), "short fits, largest absolute error", float(biggest))
    print("Smallest next-order departure", float(next_change), "across all short fits")


def audit():
    content = FILE.read_text(encoding="utf-8")
    check(content == to_csv(), "rebuild rounded rates")
    check_rates(content)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the rounded-rate CSV")
    if parser.parse_args().write:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_text(to_csv(), encoding="utf-8", newline="\n")
    audit()
