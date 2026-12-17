"""Two cubic certificates for the minimum total, using exact rational intervals."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from budget import Box, shape
from realize import rational
from windows4 import moments


@dataclass(frozen=True)
class Support:
    n: int
    w: Box
    height2: Box
    slope2: Box
    gates: int

    @property
    def lower(self):
        return self.n + self.gates

    @property
    def upper(self):
        return self.n + max(2, self.gates)

    @property
    def side(self):
        if self.slope2.lo >= 1:
            return -1
        if self.slope2.hi <= 1:
            return 1
        return 0


def support(d, n, precision=32):
    """Return a supporting line. None leaves the input undecided by this method."""
    import sympy as sp

    pts = moments(d)
    u = Q(1, n)
    w = sp.Symbol("w")
    a = u * w
    j1, j2, j3 = pts
    z = 2 * j1 - w * a
    numerator = (1 - w) ** 2 * (w * a**3 - 4 * j3) + 6 * z * (1 - w) * (j2 - w * a * a / 3) - z**3
    pol = sp.Poly(numerator, w, domain=sp.QQ)
    if pol.is_zero:
        return None

    def frac(x):
        return Q(int(x.p), int(x.q))

    for (l, h), power in reversed(pol.intervals(eps=sp.Rational(1, 10**precision), inf=0, sup=1)):
        if not 0 < l <= h < 1 or power != 1:
            continue
        mass = Box(frac(l), frac(h))
        diff, a, t, var = shape(u, mass, pts)
        y = t - a
        if not (0 < var.lo and y.lo > 0 and y.lo**2 > 27 * var.hi):
            continue
        r2 = (1 - mass) ** 2 / (12 * var)
        r = isqrt(r2.lo.numerator // r2.lo.denominator) + 1
        if not (r2.hi < r * r and r <= n):
            continue
        d2 = 3 * var
        I = a * a * ((y * y - d2) / 2 + 2 * a * y / 3 + a * a / 4)
        slope2 = 9 * I**2 / (16 * y * y * d2**3)
        return Support(n, mass, r2, slope2, r)
    return None


def dual_total(d, n0):
    """Certify two adjacent supporting lines. No extrapolation across missing roots.

    The bracketing search only finds candidates. The two final slopes give
    the global certificate even if other periods fail the test.
    """
    tried = {}

    def at(n):
        if n not in tried:
            tried[n] = support(d, n)
        return tried[n]

    a = at(n0)
    if a is None:
        return None
    if a.side == 1 and a.upper == a.lower:
        return a.lower, (a,)
    if a.side != -1:
        return None
    lo = n0
    hi = n0 + 1
    while hi <= 2 * n0 + 1:
        z = at(hi)
        if not z:
            break
        if z.side == 1:
            break
        lo = hi
        hi = n0 + 2 * (hi - n0)
    hi = min(hi, 2 * n0 + 1)
    while hi > lo + 1:
        mid = (lo + hi) // 2
        z = at(mid)
        if z and z.side == -1:
            lo = mid
        else:
            hi = mid
    a, b = at(lo), at(hi)
    if not a or not b or a.side != -1 or b.side != 1:
        return None
    best = min(a.lower, b.lower)
    if min(a.upper, b.upper) == best:
        return best, (a, b)
    return None


def realization(d, n, digits=25, epsilon=Q(1, 10**18)):
    """A rounded positive model for a strict separated solution.

    Returns a list of directed (source, target, rate, mark) transitions.
    Use the analytic continuation in the paper for exact existence.
    """
    d = tuple(map(rational, d))
    epsilon = rational(epsilon)
    sol = support(d, n)
    if sol is None:
        raise ValueError("No separated solution was certified")
    g = max(2, sol.gates)
    w = sol.w.middle()
    _, a, t, v = shape(Q(1, n), w, moments(d))
    width = (1 - w) / g
    half = g // 2
    dist2 = (v - width**2 / 12) * g / (2 * half)
    if not 0 < epsilon < 1 or digits < 10 or dist2 <= 0:
        raise ValueError("Need positive splitting, precision and bias")
    dist = Q(isqrt(dist2.numerator * 10 ** (2 * digits) // dist2.denominator), 10**digits)
    centers = [t - dist] * half + [t + dist] * half + [t] * (g - 2 * half)
    edges = []
    for j in range(n):
        rate = 1 / a
        if j < g:
            b, c = centers[j] - width / 2, centers[j] + width / 2
            if not a < b < c:
                raise ArithmeticError("Increase precision")
            rate = b / (a * c)
            edges.extend([(j, n + j, (b - a) * (c - b) / (a * b * c), 0), (n + j, j, 1 / b, 0)])
        edges.extend(
            [
                (j, (j + 1) % n, rate, int(j == n - 1)),
                (j, (j - 1) % n, rate * epsilon, -int(j == 0)),
            ]
        )
    return n + g, [(i, j, r / (1 - epsilon), v) for i, j, r, v in edges]
