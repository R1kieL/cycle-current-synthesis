"""Independent generator, real-algebra, spectral and asymptotic checks."""

from fractions import Fraction as Q
from math import prod, factorial
from random import Random

import sympy as sp
import counts as ct
from cycle import ratios, target, minimum_period, attainable
from realize import check, series, compose
from generator import count
from orders import (
    jet,
    forward,
    unidirectional_edges,
    worst,
    fourth_family,
    sharp_pair,
    power_data,
    density_moments,
)
from dual import dual_total, realization
from audit import run as extra_checks
from profiles import classify, third_gate
from leafbound import spectral_exclusion
from windows4 import cover


def direct(n, edges, L=4):
    return count(n, [(n - 1 - i, n - 1 - j, x, z) for i, j, x, z in edges], L)


def explicit(p, q, h, x):
    n = len(p)
    nxt = n
    out = []
    for i in range(n):
        j = (i + 1) % n
        out.extend(
            [
                (i, j, 1 / ((1 - q[i]) * (p[i] - h[i])), int(i == n - 1)),
                (j, i, q[i] / ((1 - q[i]) * (p[j] - h[j])), -int(i == n - 1)),
            ]
        )
        if h[i]:
            out.extend([(i, nxt, h[i] / (x[i] * (p[i] - h[i])), 0), (nxt, i, 1 / x[i], 0)])
            nxt += 1
    return nxt, out


def removed(n, sites, edges, values):
    """Obtain the erased logarithms by the actual ungated principal minor."""
    lengths = [i for i in range(n) if i not in sites]
    A = sp.zeros(n)
    for i, j, v, _ in edges:
        if i < n:
            A[i, i] += v
            if j < n:
                A[i, j] -= v
    z = sp.Symbol("z")
    minor = A.extract(lengths, lengths)
    L = len(values) + 1
    det = sp.Poly((minor + z * sp.eye(len(lengths))).det(), z)
    coeff = [Q(int(t.p), int(t.q)) for t in [det.nth(j) / det.nth(0) for j in range(L + 1)]]
    logs = series([j * y for j, y in enumerate(coeff) if j], coeff, L)
    a = density_moments(values)
    r = [Q(0)] + [
        ((-1) ** i * v - w / (i + 1)) / len(sites)
        for i, (v, w) in enumerate(zip(a, logs, strict=True))
    ]
    mu = [
        v * (-1) ** j
        for j, v in enumerate(compose([Q(1, factorial(j)) for j in range(L + 1)], r, L + 1)[1:])
    ]
    from cycle import strict

    check(strict(mu), "conditional logarithm")


def finite_rates():
    rand = Random(2512)
    cases = 0
    for n in range(2, 9):
        for g in range(n + 1):
            raw = [Q(rand.randint(1, 15)) for i in range(n)]
            p = [u / sum(raw) for u in raw]
            q = [Q(rand.randint(1, 10), 11) for i in range(n)]
            h = [u * Q(rand.randint(1, 6), 7) if i < g else Q(0) for i, u in enumerate(p)]
            x = [Q(rand.randint(1, 7), rand.randint(1, 6)) if i < g else Q(1) for i in range(n)]
            if g >= 2:
                x[1] = x[0]
            params = (p, q, h, x)
            N, edges = explicit(*params)
            cc = direct(N, edges, 6)
            check(cc[0] == 1, "unit current")
            values = ratios(cc)
            d = values[:3]
            removed(n, set(range(max(1, g))), edges, values)
            tr = ct.normalized_trace(*params)
            v = prod(q)
            expected = [1 + v, 1 - v] + [
                (1 - v) * y for y in ct.coefficients(d, (1 + v) / (1 - v))
            ]
            check(expected == tr, "transfer coefficients")
            check(not ct.excludes_gate(d, g), "rise")
            P = ct.inverse_powers(d)[1:]
            check(third_gate(n, max(1, g), *P[:2]), "third gate")
            check(bool(classify(P, n, max(1, g))), "exact profile on true data")
            if g:
                check(not ct.upper_tail_obstruction(d, g), "pole count")
                check(not spectral_exclusion(n, g, d), "leaf obstruction on true data")
            else:
                check(not ct.bare_obstruction(d, n), "bare moment bound")
                if n <= 4:
                    check(ct.exact_size(n, g, d, 0), "bare algebraic model")
            if n <= 5 or g in (0, n):
                eq, vs = ct.polynomial_system(n, g, d)
                for u, y in zip(vs, params, strict=True):
                    eq.extend(i == j for i, j in zip(u, y, strict=True))
                check(ct.solve_formula(eq)[0] is True, "SMT trace substitution")
            cases += 1
    print("Transfer, gate removal and generator checks on", cases, "graphs passed.")


def exact_example():
    c, y = Q(3, 2), Q(1, 16)
    d = (2, 0, Q(2, 25))
    a, b, k = ct.coefficients(d, c)
    x = -k / b
    H = b / (x - y)
    h, p = H / x, (a + H) / y
    check((p, h, x) == (Q(1804, 5949), Q(1280000, 12094317), Q(2033, 800)), "three-state values")
    e = sp.sqrt(3250119961)
    q = [(93531 + e) / 165800, (93531 - e) / 165800]
    check(0 < q[1] < q[0] < 1 and sp.expand(prod(q)) == sp.Rational(1, 5), "flux ratios")
    N, edges = explicit([p, 1 - p], q, [h, 0], [x, 1])
    z = sp.Symbol("z")
    U = sp.zeros(N)
    for i, j, r, mark in edges:
        U[i, i] += r
        U[i, j] -= r * sum((mark * z) ** k / sp.factorial(k) for k in range(5))
    lam = z + z**2 + z**4 / 150
    poly = sp.Poly((U + lam * sp.eye(N)).det().expand(), z, extension=e)
    check(all(poly.nth(i) == 0 for i in range(5)), "algebraic determinant")
    check(not ct.two_state(d), "two states excluded")
    print("Exact three-state algebraic witness through degree four passed.")


def constructions():
    for g in (1, 2, 3):
        for L in range(3, 10):
            obs = (5,) + (0,) * (L - 2)
            lengths = [Q(1, 10)] * 2
            check(power_data(density_moments(obs)) == target_ratios(obs), "inverse moments")
            model = forward(obs, g, lengths)
            N, edges = unidirectional_edges(model)
            check(N == g + 2 + ((L - 1) // 2) * g + int(L % 2 == 0), "path cost")
            check(direct(N, edges, L) == target(obs), "forward replay")
            if L == 4:
                check(jet(obs, g, lengths) == ct.residual(obs, g, [(2, Q(1, 10))]), "four moments")
    print("21 independent forward checks at orders 3 through 9 passed.")


def target_ratios(data):
    return tuple(map(Q, data))


def sharp():
    for n in (2, 3, 4, 7, 20, 101, 10000):
        for high in (0, 1):
            d = fourth_family(n, high)
            check(ct.first_core(d) == n, "required core")
            check(ct.excludes_gate(d, n - 1), "required branches")
            r = ct.costs(d)
            check(r.exact and r.lower == 2 * n + high, "sharp even cost")
    for n, m in [(2, 1), (3, 2), (20, 2), (10, 3), (4, 5)]:
        odd, even, cert = sharp_pair(n, m)
        check(cert["lhs"] < cert["rhs"] and min(cert["masses"]) > 0, "separated windows")
        check(odd == even[:-1], "common prefix")
        if m < 4:
            check(minimum_period(odd) == minimum_period(even) == n, "minimum core across orders")
        if n <= 3:
            for d in (odd, even):
                N, e = unidirectional_edges(forward(d, n))
                check(
                    N == worst(n, len(d) + 1) and direct(N, e, len(d) + 1) == target(d),
                    "sharp model",
                )
        print(
            "Ring",
            n,
            "orders",
            2 * m + 1,
            2 * m + 2,
            "scale",
            cert["d"],
            "totals",
            worst(n, 2 * m + 1),
            worst(n, 2 * m + 2),
        )


def signs():
    cases = [
        ((1, "1/4", "1/4"), 2),
        ((1, "1/9", "1/9"), 3),
        ((2, 0, "2/25"), 3),
        ((5, 1, 1), 4),
        ((1, 1, 1), 4),
        (("1/3", 0, "-1/10"), 9),
        (("1/2", "1/4", "53/200"), 5),
        (("1/2", "1/4", 1), 6),
        (("3/4", 0, 0), 4),
        ((1, 0, -1), 4),
        ((1, 0, -2), 6),
    ]
    for d, val in cases:
        ans = ct.costs(d, timeout_ms=0)
        check(ans.exact and ans.lower == val, (d, ans))
    for d in [(1, "3/2", 5), (1, 0, -3), ("1/4", 0, "-3/16")]:
        check(not attainable(None, None, d), "infeasible equality")
    # Three distinct candidate offsets. Unknown must never count as infeasible.
    check(ct.either([False, None]) is None and ct.either([None, True]) is True, "unknown")
    check(ct.fixed_gate((1, 1, 1), 2, 1) is False, "no gate reduction")
    check(ct.fixed_gate((1, 0, 0), 2, 1) is True, "gate reduction")
    print("Small-state decisions and excluded equalities passed.")


def supports():
    cases = [
        (("1/4", 0, "-9/50"), 131),
        (("1/4", "1/100", "-3/20"), 58),
        (("1/3", 0, "-3/10"), 44),
        ((1, 0, "-14/5"), 21),
    ]
    for data, val in cases:
        d = ct.normalize(data)
        n = ct.first_core(d)
        ans = dual_total(d, n)
        check(ans and ans[0] == val and cover(d, n) == (val, val), "global versus integer scan")
        print("Two supports", d, n, val, [u.n for u in ans[1]])
    d = ct.normalize(cases[1][0])
    N, e = realization(d, 46)
    check(
        N == 58
        and max(abs(x - y) for x, y in zip(direct(N, e), target(d), strict=True)) < Q(2, 10**19),
        "58-state check",
    )
    huge = (Q(1, 4), 0, -Q(3, 16) * (1 - Q(1, 10**8)))
    check(
        ct.first_core(huge) == 400000003 and dual_total(huge, 400000003)[0] == 400711522,
        "large count",
    )
    print("Rounded 58-state rates, and 400711522-state integer certificate passed.")


def algebra():
    M, N, T, a, w, x, u, d = sp.symbols("M N T a w x u d")
    t = (2 * M - u * w * w) / (2 * (1 - w))
    v = (N - u * u * w**3 / 3) / (1 - w) - t * t
    J = u**3 * w**4 / 4 + 3 * t * (N - u * u * w**3 / 3) - 2 * (1 - w) * t**3
    zero = lambda t: sp.cancel(t) == 0
    check(zero(J.diff(w) - (t - u * w) * (3 * v - (t - u * w) ** 2)), "simple root")
    check(
        zero(
            J.diff(u)
            - w**2 * ((u * w) ** 2 + 4 * u * w * (t - u * w) + 6 * (t - u * w) ** 2 - 6 * v) / 4
        ),
        "period derivative",
    )
    P = (x - a) * ((x - T) ** 2 - d * d)
    h = T - a
    I = a * a * ((h * h - d * d) / 2 + 2 * h * a / 3 + a * a / 4)
    check(zero(sp.integrate(P, (x, 0, a)) + I), "first integral")
    check(zero(sp.integrate(P, (x, T - d, T + d)) + 4 * h * d**3 / 3), "second integral")
    w0 = 1 - M * M / N
    sub = {w: w0, u: 0}
    check(zero(J.subs(sub) - N**2 / M) and zero(v.subs(sub)), "free endpoint")
    dJ = J.diff(w).subs(sub)
    dw = 1 / dJ
    du = -J.diff(u).subs(sub) / dJ
    check(zero((v.diff(w).subs(sub)) * dw - 1 / M), "gap coefficient")
    check(
        zero((v.diff(w).subs(sub)) * du + v.diff(u).subs(sub) + (N - M * M) ** 2 / (2 * M**3)),
        "period coefficient",
    )

    def val(p):
        return sp.factor(p.subs(sub))

    alpha = sp.factor(-val(v.diff(u)) / val(v.diff(w)))

    def half_second(p):
        return (
            val(p.diff(u, 2)) + 2 * alpha * val(p.diff(u, w)) + alpha**2 * val(p.diff(w, 2))
        ) / 2

    W = (N - M * M) ** 2 / (2 * M * M)
    Z = (N - M * M) ** 3 * (M * M + 3 * N) / (12 * M**3 * N**2)
    check(zero(val(J.diff(u)) + alpha * val(J.diff(w)) - W), "first critical coefficient")
    check(
        zero(half_second(J) - val(J.diff(w)) * half_second(v) / val(v.diff(w)) - Z),
        "second critical coefficient",
    )
    k, C, y = sp.symbols("k C y", positive=True)
    h0 = y + C / sp.sqrt(y)
    h1 = C * sp.sqrt(y) / (2 * W)
    h2 = C / sp.sqrt(y) * (-y * y / (8 * W**2) + Z / (2 * y * W))
    at = {y: k, C: 2 * k ** sp.Rational(3, 2)}
    check(
        zero((h2 - h1.diff(y) ** 2 / (2 * h0.diff(y, 2))).subs(at) - Z / W + k**3 / (3 * W**2)),
        "cost constant",
    )
    print("Dual integrals and the expansion through its constant term passed.")


def transition_algebra():
    F, e, x, D, T, b, c, d, z, L = sp.symbols("F e x D T b c d z L")
    zero = lambda t: sp.cancel(t) == 0
    l = F - x
    m1 = e + x
    M2 = F * F + 2 * F * e - D - l * l
    M3 = F**2 - F**3 - 3 * F**2 * e + 3 * F * D - T
    poly = M3 + l**3 + m1**3 / 4 - F**2 + 3 * M2 * (l + F) / 2 - 3 * m1 * (l + F) ** 2 / 4
    check(zero(4 * poly - (6 * D * x - 4 * T + e**3 + 3 * e**2 * x)), "reciprocal pole inequality")
    check(zero(M2 - m1 * (l + F) - e * x + D), "pole signs")
    A = (c - F) / 2
    B = (1 - F**2 - 6 * F * A) / 6
    summ = L**3 - 3 * A * L**2 + 3 * B * L - 2 * F * (L**2 - 2 * A * L) + F**2 * L
    check(zero(summ - L * (L**2 - (3 * c + F) * L / 2 + (1 + c * F) / 2)), "inverse spectrum")
    tangent = (d**3 - d**4) + (3 * d / 2 - 2 * d * d) * (x * x - d * d) - x**3 + x**4
    check(
        zero(tangent - (x - d) ** 2 * (x * x + (2 * d - 1) * x + d * d - d / 2)), "global tangent"
    )
    t, y = sp.symbols("t y")
    q1 = t - 2 * y
    q2 = t**2 - 2 * y**2
    q3 = t**3 - 2 * y**3
    V = (q1 * q1 + q2) / 2
    G = q1**3 - 6 * q1 * V - q3
    check(zero(V - (y - t) ** 2) and zero(G - 6 * (y - t) ** 3), "endpoint elimination")
    check(zero(1 + (2 * d * d - 1) ** 2 - 2 * d**4 - 2 * (1 - d * d) ** 2), "limiting value")
    check(
        zero(2 * d**3 - 2 * d**4 + z**3 + z**4 - (1 + z**4 - 2 * d**4) - (2 * d**3 + z**3 - 1)),
        "strict comparison",
    )
    a, b, c, d = sp.symbols("a b c d")
    ell = a + c - b
    delta = 2 * (b - a) * (c - b)
    check(zero(a**2 + c**2 - b**2 - ell**2 - delta), "local second")
    check(zero(a**3 + c**3 - b**3 - ell**3 - 3 * delta * (ell + b) / 2), "local third")
    print("Return-time identities, tangent and transition algebra passed.")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="run stress tests and redraw figures")
    args = parser.parse_args()
    finite_rates()
    exact_example()
    constructions()
    sharp()
    signs()
    supports()
    algebra()
    transition_algebra()
    from endpoint_check import check_transition
    from short_check import check_short

    check_transition()
    check_short(direct)
    extra_checks(explicit, direct)
    if args.all:
        from redteam import run
        from diagrams import draw

        run()
        draw()
    print("All checks passed.")
