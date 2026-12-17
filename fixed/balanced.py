"""One driving force with arbitrary silent topology, with either detector convention.

The entire unmarked network is reversible after the observed edge is
removed. The five-state witness through order five has fixed A=log(49).
Its two nontrivial mixed residues are handled in a common diagonal metric.
"""

from fractions import Fraction as R
from functools import cache
import sympy as sp

from invisible import Q as DRIVE, C, z, SCALE, list_at
from skellam import single
from cycle import target
from generator import count
from realize import check
from unrestricted import poly, Fit, Equation, approximate

q = sp.Rational
ZETA = q(7, 24)


@cache
def series():
    return (q(C),) + tuple(q(-1) ** i * v for i, v in enumerate(single(DRIVE, list_at(1, 6))))


def transform(d, L):
    h = series()
    return sum(sum(h[k - j] * v for j, v in enumerate(d[: k + 1])) * z**k for k in range(L + 1))


def laguerre(f, x):
    return (f.diff(z) ** 2 - f * f.diff(z, 2)).subs(z, x)


def fixed_lower():
    """Two opposite Laguerre tests suffice on the whole coefficient line."""
    p = series()
    check(p[4] > 0, "no three states through four")
    d = (1, -p[5] / p[4])
    H = transform(d, 4)
    D = 1 + d[1] * z
    check(laguerre(H - ZETA * D, -6 / SCALE) < 0, "no four states through five")
    u = sp.Symbol("u")
    v = -(p[6] + u * p[5]) / p[4]
    H, D = transform((1, u, v), 5), 1 + u * z + v * z**2
    for s, pt, sign in ((1, -6, 1), (-1, -2, -1)):
        val = sp.Poly(laguerre(H - s * ZETA * D, pt / SCALE), u, domain=sp.QQ)
        cut = q(347, 1000)
        check(
            val.degree() == 2
            and val.LC() < 0
            and val.eval(cut) < 0
            and sign * val.diff().eval(cut) < 0,
            "disjoint necessary intervals",
        )


def free_lower():
    """Order eight, size five. Test real-rootedness in both possible drive boxes."""
    c = sp.Symbol("c")
    a = single(DRIVE, list_at(1, 8))
    b = single(R(1, 3), list_at(1, 8))
    p = [c] + [
        (-1) ** i * (x + (c - C) * (y - x) / (2 - C))
        for i, (x, y) in enumerate(zip(a, b, strict=True))
    ]
    M = sp.Matrix([[p[i - j] for j in range(3)] for i in range(6, 9)])
    eq = sp.Poly(M.det(), c, domain=sp.QQ)
    D = sum((-z) ** j * M[:2, [l for l in range(3) if l != j]].det() for j in range(3))
    d = sp.Poly(D, z)
    H = sum(sum(p[i - j] * d.nth(j) for j in range(min(i, 2) + 1)) * z**i for i in range(6))
    w = sp.Symbol("w")
    val = sp.Poly(laguerre(H - w * D, -6 / SCALE), w)
    f = sp.Poly(val.nth(0) + val.nth(2) * (c * c - 1), c, domain=sp.QQ)
    g = sp.Poly(val.nth(1), c, domain=sp.QQ)
    disc = f * f - g * g * sp.Poly(c * c - 1, c)
    active = sp.Poly(d.nth(0), c)
    check(eq.degree() == 3 and eq.count_roots(0, 1) == 1, "one invalid root")
    for delta in (q("2.2657235257115e-11"), q("2.2718333363434e-6")):
        lo, hi = q(C) + delta - q("1e-18"), q(C) + delta + q("1e-18")
        check(eq.count_roots(lo, hi) == 1 and not active.count_roots(lo, hi), "simple kernel")
        check(not disc.count_roots(lo, hi), "nonvanishing test")
        check(f.eval(lo) + sp.sqrt(lo**2 - 1) * g.eval(lo) < 0, "Laguerre sign")


def witness():
    d = (q(1), q(".33407"), q(".028028"))
    P = poly(transform(d, 5))
    leading = P.LC()
    check(leading > 0, "leading term")
    H = P.monic()
    R0 = poly(sum(t * z**i for i, t in enumerate(d))).mul_ground(1 / leading)
    a = R0.mul_ground((q(C) + 1) / 2)
    b = R0.mul_ground((q(C) - 1) / 2)
    check(a == b.mul_ground(49) and R0.discriminant() < 0, "balanced quadratic")
    m = R("6.235")
    times = tuple(map(R, ("4.152", "6.128", "7.5")))
    D = poly(prod_linear(times))
    J = H * D + D**2 * q(m) + (a * b).mul_ground(1 / q(m))
    check(J.LC() == 1 and J.eval(0) > 0, "principal minors")
    cuts = tuple(map(R, ("2.94", "5.7", "6.4177", "8.8")))
    check(all(J.eval(-x) < 0 for x in cuts), "negative separators")
    for i, x in enumerate(times):
        check(cuts[i] < x < cuts[i + 1] and J.eval(-x) > 0, "positive separators")
    residues = [a.eval(-t) / D.diff().eval(-t) for t in times]
    check(residues[0] > -residues[1] > 0 and residues[2] > 0, "two compatible columns")
    return Fit(5, 5, Equation(a, b, H), times, m, D, J)


def prod_linear(times):
    return sp.prod(z + t for t in times)


def ratio_polynomials(c, L):
    first = single(DRIVE, list_at(1, L))
    second = single(R(1, 3), list_at(1, L))
    return [c] + [
        (-1) ** j * (a + (c - C) * (b - a) / (2 - C))
        for j, (a, b) in enumerate(zip(first, second, strict=True))
    ]


def direct_witness():
    """Free drive, parallel channel allowed. A five-state fit through eight."""
    t = q(".142317")
    c = (1 + t * t) / (1 - t * t)
    p = ratio_polynomials(c, 8)
    M = sp.Matrix([[p[i - j] for j in range(1, 4)] for i in range(6, 9)])
    d = [1, *list(M.inv() * sp.Matrix([-p[i] for i in range(6, 9)]))]
    coeff = [sum(p[i - j] * d[j] for j in range(min(i, 3) + 1)) for i in range(9)]
    check(not any(coeff[6:]) and coeff[5] > 0 and min(d) > 0, "eight terms")
    H = poly(sum(v * z**k for k, v in enumerate(coeff[:6]))).monic()
    D0 = poly(sum(v * z**k for k, v in enumerate(d))).mul_ground(1 / coeff[5])
    a = D0.mul_ground((c + 1) / 2)
    b = D0.mul_ground((c - 1) / 2)
    check(b == a.mul_ground(t * t), "single variable drive")
    m = R("9.42")
    times = tuple(map(R, ("1.10929", "7", "16.55")))
    D = poly(prod_linear(times))
    J = H * D + D**2 * q(m) + (a * b).mul_ground(1 / q(m))
    cuts = tuple(map(R, ("1.10923", "2.98", "10", "22")))
    check(J.eval(0) > 0 and all(J.eval(-x) < 0 for x in cuts), "negative separators")
    for i, x in enumerate(times):
        check(cuts[i] < x < cuts[i + 1] and J.eval(-x) > 0, "positive separators")
    residues = [a.eval(-t) / D.diff().eval(-t) for t in times]
    check(residues[1] > -residues[2] > 0 and residues[0] > 0, "mix last two")
    return Fit(5, 8, Equation(a, b, H), times, m, D, J)


def movable_lower():
    """All real roots for the three free-drive tests with a silent direct channel."""
    from budget import Box, interval
    from stability import sqrt_up, GRID

    c = sp.Symbol("c")
    p = ratio_polynomials(c, 9)

    def evaluate(f, y):
        b = interval(0)
        for a in sp.Poly(f, c).all_coeffs():
            b = b * y + R(a)
        return b

    for n in (3, 4, 5):
        m = n - 2
        M = sp.Matrix([[p[i - j] for j in range(m + 1)] for i in range(n + 1, n + m + 2)])
        eq = sp.Poly(M.det(), c)
        d = [(-1) ** j * M[:m, [i for i in range(m + 1) if i != j]].det() for j in range(m + 1)]
        active = 0
        for (a, b), multiplicity in eq.intervals(eps=q(1, 10**58)):
            check(multiplicity == 1 and (b <= 1 or a > 1), "drive threshold")
            if b <= 1:
                continue
            y = Box(R(a), R(b))
            beta = Box(sqrt_up(y.lo**2 - 1) - R(1, GRID), sqrt_up(y.hi**2 - 1))
            den = [evaluate(dj, y) for dj in d]
            check(den[0].hi * den[0].lo > 0, "one-dimensional kernel")
            if (den[0] * den[-1]).hi < 0:
                continue
            H = [
                evaluate(sum(p[k - j] * d[j] for j in range(min(k, m) + 1)), y)
                for k in range(n + 1)
            ]
            active += 1
            if n == 3:
                check(a > 4, "large drive parameter")
                P = [
                    w + beta * v for w, v in zip(H, [*den, interval(0), interval(0)], strict=True)
                ]
                check((P[2] ** 2 - 3 * P[1] * P[3]).hi < 0, "nonreal derivative")
            else:
                P = [
                    w - beta * v for w, v in zip(H, [*den, interval(0), interval(0)], strict=True)
                ]
                x = -6 / SCALE
                f = sum(w * x**k for k, w in enumerate(P))
                g = sum(k * w * x ** (k - 1) for k, w in enumerate(P) if k)
                h = sum(k * (k - 1) * w * x ** (k - 2) for k, w in enumerate(P) if k >= 2)
                check((g**2 - f * h).hi < 0, "violated Laguerre inequality")
        check(active == (2 if n == 5 else 1), "remaining roots")


def fixed_parallel():
    """Exclude four states at order five with the prescribed drive."""
    p = series()
    u = sp.Symbol("u")
    v = -(p[5] + u * p[4]) / p[3]
    stop = -p[5] / p[4]
    P = transform([1, u, v], 4) - ZETA * (1 + u * z + v * z * z)
    disc = sp.Poly(sp.discriminant(P, z), u)
    check(disc.eval(0) < 0 and not disc.count_roots(0, stop), "negative quartic discriminant")


def fixed_cover():
    """A two-dimensional subdivision excluding five states at order six."""
    from math import comb
    from pathlib import Path
    import json
    from detection import unit
    from sixth_order import certificates, numerator, input_series, split, rejects, dot

    p = input_series()
    V = [
        (a, -(p[6] * a + p[4] * b + p[3] * c) / p[5], b, c)
        for a, b, c in [(R(1), R(0), R(0)), (R(0), R(1, 30), R(0)), (R(0), R(0), R(1, 6000))]
    ]
    for v in V:
        check(min(v) >= 0 and numerator(v, p)[6] == 0, "sixth row")
    directory = Path(__file__).resolve().parent / "certificates"
    levels = json.loads((directory / "balanced.json").read_text())
    check(all(j != 2 for j, _ in levels), "do not require real poles of the cross return")
    tests = []
    for i in range(6):
        coeff = [numerator(v, p)[i] for v in V]
        tests.append([[a + b for a in coeff] for b in coeff])
    tests += certificates(V, "balanced.json", degree=5)
    cuts = json.loads((directory / "balanced-cuts.json").read_text())

    @cache
    def rows(code):
        entry = cuts[code]
        index = None
        if entry.startswith("d"):
            tag, entry = entry.split(":")
            index = int(tag[1:])
            check(0 <= index <= 2, "principal coefficient")
        x = R(entry)

        def shifted(a, k):
            return sum(v * comb(j, k) * x ** (j - k) for j, v in enumerate(a) if j >= k)

        pol = []
        for sign in (-1, 1):
            A = [
                [
                    u + sign * R(7, 24) * b
                    for u, b in zip(numerator(v, p)[:6], [*v, 0, 0], strict=True)
                ]
                for v in V
            ]
            pol.append([[shifted(a, k) for a in A] for k in range(6)])
        neg = [shifted(v, index) for v in V] if index is not None else None
        return pol, neg

    stack = [[unit(3, i) for i in range(3)]]
    counts = [0, 0, 0]
    for op in map(int, (directory / "balanced.tree").read_text().split()):
        T = stack.pop()
        if op < 0:
            check(-op <= 3, "edge code")
            stack.extend(split(T, -op - 1))
        elif op < 10000:
            check(0 < op <= len(tests) and rejects(tests[op - 1], T, False), "quadratic test")
            counts[0] += 1
        else:
            pol, neg = rows(op - 10000)
            if neg is not None:
                check(all(dot(r, w) > 0 for r in pol[1] for w in T), "positive definite shift")
                check(all(dot(neg, w) < 0 for w in T), "principal coefficient impossible")
                counts[2] += 1
            else:
                changes = []
                for rows0 in pol:
                    signs = []
                    for r in rows0:
                        d = [dot(r, w) for w in T]
                        check(min(d) > 0 or max(d) < 0, "translation signs")
                        signs.append(d[0] > 0)
                    changes.append(sum(a != b for a, b in zip(signs[:-1], signs[1:], strict=True)))
                check(abs(changes[0] - changes[1]) > 1, "root count")
                counts[1] += 1
    check(not stack and counts == [217, 524, 458], "full balanced subdivision")
    return tuple(counts)


def graph_check(F, expected):
    graph = approximate(F, 68, balanced=True)
    check(
        len(graph) == 16 + 2 * int(F.L == 8) and all(v > 0 for _, _, v, _ in graph),
        "positive edge pairs",
    )
    rates = {(i, j): v for i, j, v, b in graph if b == 0}
    check(((0, 1) in rates) == ((1, 0) in rates) == (F.L == 8), "direct channel")
    silent = {0: R(1)}
    stack = [0]
    while stack:
        i = stack.pop()
        for (a, b), v in rates.items():
            if a != i:
                continue
            w = silent[a] * v / rates[b, a]
            if b in silent:
                check(abs(w / silent[b] - 1) < R(1, 10**60), "silent detailed balance")
            else:
                silent[b] = w
                stack.append(b)
    check(len(silent) == 5, "connected")
    fw = next(v for i, j, v, k in graph if k == 1)
    bw = next(v for i, j, v, k in graph if k == -1)
    check(abs(fw / (bw * silent[1]) - expected) < R(1, 10**60), "affinity")
    values = count(5, graph, F.L + 1)
    err = [abs(x - y) for x, y in zip(values, target(list_at(1, F.L + 1)), strict=True)]
    check(max(err[:-1]) < R(1, 10**56) and err[-1] > R(1, 10**10), "rounded single-drive fit")
    print("One drive, order", F.L)
    print("Five-state absolute error", float(max(err[:-1])), "next difference", float(err[-1]))
    return graph


def replay():
    fixed_lower()
    free_lower()
    fixed_parallel()
    movable_lower()
    print("Sixth-order common-drive cover", fixed_cover())
    graph_check(witness(), 49)
    graph_check(direct_witness(), 1 / R(".142317") ** 2)
    print("First six-state orders at one fixed and one free drive, no parallel: 6, 8.")
    print("First six-state orders with a silent direct channel allowed: 6, 9.")


if __name__ == "__main__":
    replay()
