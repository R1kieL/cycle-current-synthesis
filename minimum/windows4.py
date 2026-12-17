"""Certified low-dimensional bounds for arbitrary triples.

A successful interval calculation proves a bound. A missed bracket means
only that this shortcut did not decide the question.
"""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from budget import Box, interval


def moments(d):
    from realize import rational

    f, s, k = map(rational, d)
    return f / 2, (3 * f * f - s) / 6, (15 * f**3 - 10 * f * s + f * k) / 24


def compare(d, n):
    """Locate the decreasing root and test the two-interval construction.

    Returns the rigorous lower and upper counts of off-cycle states at period n.
    None denotes failure of this sufficient test, not infeasibility.
    """
    from dual import support

    row = support(d, n)
    if row:
        return row.gates, max(2, row.gates)
    return None


def cover(d, n0):
    """If every competing period is treated, return an exact integer interval."""
    best = 2 * n0 + 1
    lower = best
    n = n0
    while n < best:
        entry = compare(d, n)
        if entry is None:
            from counts import bare_obstruction

            if n == best - 1 and bare_obstruction(d, n):
                break
            return None
        g, h = entry
        lower = min(lower, n + g)
        best = min(best, n + h)
        n += 1
    return lower, best


def one_leaf_root(d, n, g):
    """A simple bottom-boundary crossing in a one-parameter forward family.

    The n-g ungated sites all have the same waiting time. Each designated
    site uses one leaf. The Jacobian restores all moments at small reverse bias.
    """
    import sympy as sp

    if g == n:
        return False
    t = sp.Symbol("t")
    m = n - g
    x, y, z, u = [(j * v - m * t**j) / g for j, v in enumerate((1,) + moments(d), 1)]
    a = x
    b = (y - x * x) / 2
    c = (2 * z - 3 * x * y + x**3) / 6
    e = (6 * u - 8 * x * z - 3 * y * y + 6 * x * x * y - x**4) / 24
    poly = sp.Poly(b * e - c * c, t, domain=sp.QQ)
    if poly.is_zero:
        return False
    for (lo, hi), r in poly.intervals(inf=0, sup=sp.Rational(1, m), eps=sp.Rational(1, 10**20)):
        if r != 1 or lo <= 0:
            continue
        interval_t = Box(Q(int(lo.p), int(lo.q)), Q(int(hi.p), int(hi.q)))

        def pos(expr, interval_t=interval_t):
            value = interval(0)
            for coeff in sp.Poly(expr, t, domain=sp.QQ).all_coeffs():
                value = value * interval_t + Q(int(coeff.p), int(coeff.q))
            return value.lo > 0

        if all(pos(v) for v in (a, b, a * c - b * b)):
            return True
    return False
