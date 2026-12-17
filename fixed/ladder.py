"""Exact drive thresholds with the same observed current cumulants.

For Q=exp(-A), F=3, S=27/2-6V, K=100, and 1/5<=V<=1/4, this module
determines the minimum total through order three and through order four.
Only rational arithmetic and integer square roots are used in the decisions.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import isqrt

from drive import bias, log_range
from realize import rational, check

DEFAULT = R(5, 24)


def validate(value):
    v = rational(value)
    if not R(1, 5) <= v <= R(1, 4):
        raise ValueError("Use 1/5 <= V <= 1/4")
    return v


def data(v=DEFAULT):
    v = validate(v)
    return R(3), R(27, 2) - 6 * v, R(100)


def power_bounds(lo, hi, n, scale):
    """Repeated squaring with outward rounding, including the final product."""

    def up(a):
        return R(-((-scale * a) // 1), scale)

    def down(a):
        return R((scale * a) // 1, scale)

    s, t = R(1), R(1)
    while n:
        if n % 2:
            s, t = down(s * lo), up(t * hi)
        lo, hi = down(lo * lo), up(hi * hi)
        n //= 2
    return s, t


def boundary(n, v=DEFAULT, bits=80):
    """Return certified rational bounds on Q_n. Coincident bounds are exact."""
    v = validate(v)
    if not isinstance(n, int) or n < 1 or not isinstance(bits, int) or bits < 2:
        raise ValueError("Use n>=1 and bits>=2")
    c2 = 4 * n * n * v + R(2, 3)
    s, t = isqrt(c2.numerator), isqrt(c2.denominator)
    if s * s == c2.numerator and t * t == c2.denominator:
        x = R(s - t, s + t)
        if n <= bits * 2:
            return x**n, x**n
    scale = 1 << (bits + n.bit_length() + 5)
    a = isqrt((c2.numerator * scale**2) // c2.denominator)
    lo, hi = R(a - scale, a + scale), R(a + 1 - scale, a + 1 + scale)
    return power_bounds(lo, hi, n, scale)


def before(q, n, v=DEFAULT):
    """Strict comparison Q < Q_n, including exact rational thresholds."""
    q = bias(q)
    bits = 64
    while True:
        a, b = boundary(n, v, bits)
        if q < a:
            return True
        if q >= b:
            return False
        bits *= 2


def admissible(q, v=DEFAULT):
    q = bias(q)
    v = validate(v)
    terms = 12
    while True:
        lo, hi = log_range(q, terms)
        if lo * lo * v > 1:
            return True
        if hi * hi * v <= 1:
            return False
        terms *= 2


@dataclass(frozen=True)
class Step:
    ring: int
    attachments: int
    third: int
    fourth: int


def staircase(q, v=DEFAULT):
    """Minimum ring, minimum attachment count and two exact totals."""
    v = validate(v)
    q = bias(q)
    if not admissible(q, v):
        return None
    if before(q, 1, v):
        return Step(2, 1, 3, 4)
    lo, hi = 1, 2
    while not before(q, hi, v):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        n = (lo + hi) // 2
        if before(q, n, v):
            hi = n
        else:
            lo = n
    return Step(hi, hi, 2 * hi, 2 * hi + 1)


def example(n, v=DEFAULT):
    """Produce a rational Q strictly inside the requested plateau."""
    if not isinstance(n, int) or n < 2:
        raise ValueError("Use n >= 2")
    bits = 32
    while True:
        _, lo = boundary(n - 1, v, bits)
        hi, _ = boundary(n, v, bits)
        if hi > lo:
            q = (lo + hi) / 2
            check(staircase(q, v) == Step(n, n, 2 * n, 2 * n + 1), "plateau")
            return q
        bits *= 2


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("Q", nargs="*", default=["1/10", "11/100", "1/9", "0.1118", "0.112"])
    parser.add_argument("--variance", default="5/24", help="exact V between 1/5 and 1/4")
    parser.add_argument("--period", type=int, help="find a rational Q inside plateau n")
    args = parser.parse_args()
    print("F, S, K", *(str(x) for x in data(args.variance)))
    for q in [example(args.period, args.variance)] if args.period else args.Q:
        print("Q =", q, staircase(q, args.variance) or "infeasible at all periods")
