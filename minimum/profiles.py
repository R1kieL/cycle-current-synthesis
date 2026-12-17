"""A univariate, exact alternative to the gate inequalities at order four.

Inputs are (P2,P3,P4) with P_j = j M_{j-1}. The mean P1 is one.
The signed profiles are limits for a strict fourth-order problem.
No assumption of positive reverse rates is relaxed in the final conclusion.
"""

from fractions import Fraction as Q
from time import monotonic
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from budget import Box


def sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def third_gate(n, g, f, q):
    """Exact gate criterion through order three, f=P2 and q=P3.

    Only two consecutive integer multiplicities can minimize the threshold.
    Search them by rational bisection in the integer t.
    """
    if not 1 <= g <= n or n < 2:
        raise ValueError("Need n>=2, 1<=g<=n")
    f, q = Q(f), Q(q)
    if f <= Q(1, n):
        return False
    if q > f * f:
        return True
    first = max(0, f.denominator // f.numerator - g + 1)
    last = min(n - g, (f.denominator - 1) // f.numerator)
    if first > last:
        return False
    lo, hi = first, last
    while hi > lo:
        mid = (lo + hi) // 2
        if f * (3 * mid + 2 * g) ** 2 >= 9 * mid + 8 * g:
            hi = mid
        else:
            lo = mid + 1
    for t in range(max(first, lo - 1), lo + 1):
        if t == 0:
            if 4 * q > 3 * f * f + Q(1, g * g):
                return True
        else:
            D = t * f - 1
            G = t * t * q - 1 - 3 * D
            if G > 0 and g * (g + t) * G**2 > (2 * g + t) ** 2 * (-D) ** 3:
                return True
    return False


def two(data, A, C):
    """Test P_j=A*x^j+C*y^j for j<=3 and a strict surplus at j=4.

    A may be negative. Require 0<x<y, C>0, A+C>0 and A nonzero.
    """
    f, q, r = data
    L = A + C
    D = L * f - 1
    if A * D <= 0 or A * (A - C * D) <= 0:
        return False
    G = L * L * q - 1 - 3 * D
    if sign(G) != sign(A * (A - C)) or A * C * G * G != (A - C) ** 2 * D**3:
        return False
    return L**3 * r > 1 + 6 * D + 4 * G + Q(A * A - A * C + C * C, A * C) * D * D


def frac(x):
    return Q(int(x.p), int(x.q))


class Root:
    """A real root of an irreducible rational polynomial, with exact signs."""

    def __init__(self, poly, lo, hi):
        self.poly = poly
        self.lo = lo
        self.hi = hi

    def test(self, poly):
        p = poly.rem(self.poly)
        if p.is_zero:
            return 0
        if p.degree() == 0:
            return sign(p.nth(0))
        values = [frac(x) for x in p.all_coeffs()]
        while True:
            x = Box(frac(self.lo), frac(self.hi))
            v = Box(values[0], values[0])
            for y in values[1:]:
                v = v * x + y
            if v.lo > 0:
                return 1
            if v.hi < 0:
                return -1
            # A nonzero remainder cannot vanish at a root of this factor.
            mid = (self.lo + self.hi) / 2
            if self.poly.eval(mid) * self.poly.eval(self.lo) < 0:
                self.hi = mid
            else:
                self.lo = mid


def three(data, A, B, C):
    """Three distinct positive positions of integer weights A,B,C.

    Keep the middle position as the only variable. The two outer weights
    are positive. B can be negative. The endpoint order and the sign lost
    on squaring are checked at each isolated real root.
    """
    import sympy as sp

    f, q, r = (sp.Rational(x.numerator, x.denominator) for x in data)
    L = A + C
    x = sp.Poly(sp.Symbol("x"), domain=sp.QQ)
    p = 1 - x * B
    D = (f - x**2 * B) * L - p**2
    G = (q - x**3 * B) * L**2 - p**3 - p * D * 3
    pol = G if A == C else G**2 * (A * C) - D**3 * (A - C) ** 2
    # If identically zero a valid ordered triple would continue to a
    # whole interval, contradicting the nonsingular Vandermonde Jacobian.
    if pol.is_zero:
        return False
    z = x * L - p
    left = p**2 * A - D * C
    surplus = ((r - x**4 * B) * L**3 - p**4 - p**2 * D * 6 - p * G * 4) * (A * C) - D**2 * (
        A * A - A * C + C * C
    )
    for factor, _ in pol.factor_list()[1]:
        for (lo, hi), _ in factor.intervals(eps=sp.Rational(1, 10**10), inf=0):
            t = Root(factor, lo, hi)
            if t.test(x) <= 0 or t.test(p) <= 0 or t.test(D) <= 0:
                continue
            if t.test(left) <= 0 or t.test(G) != sign(A - C):
                continue
            order = (D * C - z**2 * A) if t.test(z) <= 0 else (D * A - z**2 * C)
            if t.test(order) > 0 and t.test(surplus) > 0:
                return True
    return False


@lru_cache(maxsize=2048)
def bare_limit(data, n, deadline=None):
    """Return least designated count from a bare limiting profile, or zero."""
    f, q, r = data
    if not (Q(1, n) < f <= 1 and f * f <= q and q * q < f * r):
        return 0
    if q == f * f:
        return 2 if f.numerator == 1 and f.denominator < n and r > f**3 else 0
    for j in range(max(2, 1 + int(1 / f)), n + 1):
        for i in range(1, j):
            if deadline is not None and monotonic() >= deadline:
                raise TimeoutError("Profile search budget")
            if two(data, i, j - i):
                return 1
    # A fourth-power minimum with three distinct positive values uses
    # every coordinate, and the middle value occurs only once.
    for i in range(1, n - 1):
        if deadline is not None and monotonic() >= deadline:
            raise TimeoutError("Profile search budget")
        if three(data, i, 1, n - 1 - i):
            return 1
    return 0


def classify(data, n, g, deadline=None):
    """Return a witness type at (n,g), or None. Use exact rational P_j."""
    if not (2 <= n and 1 <= g <= n):
        raise ValueError("Need n>=2, 1<=g<=n")
    data = tuple(map(Q, data))
    if data[0] <= Q(1, n):
        return None
    limit = bare_limit(data, n, deadline)
    if limit and limit <= g:
        return "bare limit", limit
    k = n - g
    # A collapsed lower interval with at least one plain middle length.
    for j in range(1, min(k + 1, g)):
        for t in range(k - j + 1):
            if deadline is not None and monotonic() >= deadline:
                raise TimeoutError("Profile search budget")
            if two(data, j - g, g + t):
                return "zero left endpoint", j, t
    # Every plain length is one of the two outer endpoints.
    for t in range(k + 1):
        if deadline is not None and monotonic() >= deadline:
            raise TimeoutError("Profile search budget")
        if three(data, n - t, -g, g + t):
            return "three endpoints", t
    return None
