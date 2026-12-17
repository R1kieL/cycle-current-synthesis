"""Exact tests and small finite-rate constructions at prescribed affinity.

The driving parameter is Q = exp(-A) in (0,1). All exposed rational inputs
accept integers, fractions and strings. The inverse construction takes a
rational f = coth(A/(2n))/n instead. No binary floats enter decisions.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from cycle import Pencil, ratios, split_moments, strict, target
from realize import check, rational, compose, revert, series, transfer


def bias(value):
    q = rational(value)
    if not 0 < q < 1:
        raise ValueError("Expected 0 < Q = exp(-A) < 1")
    return q


def from_f(n, f):
    f = rational(f)
    if not isinstance(n, int) or n < 2 or n * f <= 1:
        raise ValueError("A finite realization requires n >= 2 and n*f > 1")
    return ((n * f - 1) / (n * f + 1)) ** n


def jet(data):
    """Inverse of the unit-current SCGF, in ascending powers."""
    c = target(data)
    return revert([R(0)] + [y / factorial(j) for j, y in enumerate(c, 1)], len(c) + 1)


def composition(n, f, size):
    """Taylor coefficients of G_n as a function of B."""
    f = rational(f)
    if not isinstance(n, int) or n < 1 or f <= R(1, n):
        raise ValueError("Use n >= 1 and f > 1/n")
    return [R(0)] + [
        (R(1) if j % 2 else f) / (n ** (j - 1 if j % 2 else j - 2) * factorial(j))
        for j in range(1, size)
    ]


def inverse_moments(n, f, data):
    b = jet(data)
    seq = compose(composition(n, f, len(b)), b, len(b))
    return tuple((-1) ** j * y for j, y in enumerate(seq[1:]))


def observations(n, f, moments):
    """Invert a specified list of moments of G_n(B(z))/z."""
    mu = tuple(map(rational, moments))
    if len(mu) < 2 or mu[0] != 1:
        raise ValueError("Need at least two moments starting with one")
    size = len(mu) + 1
    g = [R(0)] + [(-1) ** j * y for j, y in enumerate(mu)]
    b = compose(revert(composition(n, f, size), size), g, size)
    c = revert(b, size)
    return ratios([a * factorial(j) for j, a in enumerate(c[1:], 1)])


def spectral(data):
    return tuple((-1) ** j * x for j, x in enumerate(jet(data)[1:]))


def _log_range(y, terms):
    """Enclose log(y) for rational 1 <= y <= 2 by the atanh series."""
    u = (y - 1) / (y + 1)
    value, power = R(0), u
    for k in range(terms):
        value += 2 * power / (2 * k + 1)
        power *= u * u
    return value, value + 2 * power / ((2 * terms + 1) * (1 - u * u))


@lru_cache(maxsize=128)
def log_range(q, terms=16):
    """Two rational bounds on -log(q)."""
    q = bias(q)
    if not isinstance(terms, int) or terms < 1:
        raise ValueError("Need at least one series term")
    j = q.denominator.bit_length() - q.numerator.bit_length()
    if q * 2**j > 1:
        j -= 1
    lo, hi = _log_range(R(2), terms)
    a, b = _log_range(1 / (q * 2**j), terms)
    return j * lo + a, j * hi + b


def free_length(q, data):
    """Strict test at n=infinity. For algebraic Q, log(Q) is transcendental."""
    q = bias(q)
    pencil = Pencil.from_data(None, data)
    if not strict(pencil.at(0)):
        return False
    k = 8
    while True:
        lo, hi = log_range(q, k)
        if strict(pencil.at(2 / lo)):
            return True
        if not strict(pencil.at(2 / hi)):
            return False
        k *= 2


@lru_cache(maxsize=512)
def rational_radical(q, n):
    """Return the exact positive n-th root if rational, or None."""
    from sympy import integer_nthroot

    if n < 1:
        raise ValueError("Invalid root degree")
    if n >= q.denominator.bit_length():
        return None
    a, x = integer_nthroot(q.numerator, n)
    b, y = integer_nthroot(q.denominator, n)
    return R(int(a), int(b)) if x and y else None


def root_interval(q, n, bits=72):
    """Enclose q**(1/n). Avoid integers of size n*bits at very long periods."""
    from sympy import integer_nthroot

    if n <= 512:
        a, _ = integer_nthroot((q.numerator << (n * bits)) // q.denominator, n)
        return R(int(a), 1 << bits), R(int(a) + 1, 1 << bits)
    lo, hi = log_range(q, bits // 3 + 4)
    # Range reduction for exp(A/n), with outward-rounded dyadic bounds
    # after each squaring. An extremely small root can be enclosed by zero
    # and the desired last unit.
    if lo >= n * bits:
        return R(0), R(1, 1 << bits)
    j = 0
    while hi > n * 2**j:
        j += 1
    scale = 1 << (bits + 2 * j + 8)
    x, y = lo / (n * 2**j), hi / (n * 2**j)
    # Preserve enclosures while removing large denominators from the
    # logarithm series before taking successive Taylor powers.
    x, y = R((scale * x) // 1, scale), R(-((-scale * y) // 1), scale)
    a = b = t = u = R(1)
    k = 0
    while u * scale > 1:
        k += 1
        t *= x / k
        u *= y / k
        a += t
        b += u
    a, b = 1 / (b + 2 * u / (k + 1)), 1 / a
    for _ in range(j):
        a = R((scale * a * a) // 1, scale)
        b = R(-((-scale * b * b) // 1), scale)
    return a, b


def _algebraic_feasible(pencil, q, degree):
    """Exact signs of pencil minors at x = q**(1/degree).

    Work in a single univariate polynomial ring even on a singular
    boundary. Evaluating algebraic matrix entries separately can cause
    a large and unnecessary growth of intermediate extension degrees.
    """
    import sympy as sp

    n = pencil.n
    x = sp.Symbol("x")
    radical = sp.Poly(x**degree - q, x, domain=sp.QQ)
    # Multiply every moment by the same positive n*(1-x).
    seq = [n * a + b + (b - n * a) * x for a, b in zip(pencil.constant, pencil.slope, strict=True)]
    L = len(seq)

    def sign(rows):
        block = sp.Matrix([seq[j : j + len(rows)] for j in rows])
        P = sp.Poly(block.det(method="domain-ge"), x, domain=sp.QQ).rem(radical)
        if P.is_zero or P.gcd(radical).count_roots(0, 1):
            return 0
        coeff = [R(c) for c in P.all_coeffs()]
        bits = 48
        while True:
            lo, hi = root_interval(q, degree, bits)
            a = b = coeff[0]
            for t in coeff[1:]:
                a, b = a * (lo if a >= 0 else hi) + t, b * (hi if b >= 0 else lo) + t
            if a > 0:
                return 1
            if b < 0:
                return -1
            bits *= 2

    r = 0
    while r < L // 2 and sign(list(range(1, r + 2))) > 0:
        r += 1
    if any(sign(list(range(i))) <= 0 for i in range(1, min(r + 1, (L + 1) // 2) + 1)):
        return False
    # Each extra row must satisfy the recurrence of the leading
    # nonsingular shifted block. This includes the zero-sequence case.
    return all(sign([*range(1, r + 1), j]) == 0 for j in range(r + 1, L - r))


def works(n, q, data):
    """Feasibility at integer n and rational Q, including singular equalities."""
    q = bias(q)
    if not isinstance(n, int) or n < 2:
        raise ValueError("Need an integer period n >= 2")
    pencil = Pencil.from_data(n, data)
    x = rational_radical(q, n)
    if x is not None:
        try:
            split_moments(pencil.at((1 + x) / (n * (1 - x))))
            return True
        except ValueError:
            return False
    if not strict(pencil.at(R(1, n))):
        return False
    bits = 64
    while True:
        lo, hi = root_interval(q, n, bits)
        if hi < 1 and strict(pencil.at((1 + hi) / (n * (1 - hi)))):
            return True
        if not strict(pencil.at((1 + lo) / (n * (1 - lo)))):
            return False
        if bits == 64:
            # A boundary requires a nonzero pencil determinant of degree
            # at most ceil(L/2) to vanish. The degree of a positive rational
            # radical is the least d | n for which q**(d/n) is rational.
            for d in range(2, min(n, (len(pencil.constant) + 1) // 2) + 1):
                if n % d:
                    continue
                root = rational_radical(q, n // d)
                if root is not None:
                    return _algebraic_feasible(pencil, root, d)
        bits *= 2


def shortest(q, data):
    """Minimum feasible period. Return None for global impossibility."""
    q = bias(q)
    data = tuple(map(rational, data))
    if not free_length(q, data):
        return None
    lo, hi = 1, 2
    while not works(hi, q, data):
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if works(mid, q, data):
            hi = mid
        else:
            lo = mid
    return hi


@dataclass(frozen=True)
class Plan:
    n: int
    f: R
    rules: tuple

    @property
    def size(self):
        return self.n + sum(len(side) for _, side in self.rules)

    def edges(self):
        """Full finite-rate generator. The last ring edge carries the field."""
        nxt = self.n
        for i, (delta, side) in enumerate(self.rules):
            j = (i + 1) % self.n
            yield i, j, self.n * (self.n * self.f + 1) / (2 * delta), int(j == 0)
            yield j, i, self.n * (self.n * self.f - 1) / (2 * self.rules[j][0]), -int(j == 0)
            prev = i
            for a, b in side:
                yield prev, nxt, a, 0
                yield nxt, prev, b, 0
                prev = nxt
                nxt += 1


def small_plan(n, f, data):
    """Positive rational paths for rational f, with a single top-moment correction."""
    f = rational(f)
    from_f(n, f)
    mu = Pencil.from_data(n, data).at(f)
    return Plan(n, f, corrected_rules(n, mu))


def corrected_rules(n, mu):
    """Return equal-mass paths, correcting the last moment at one site."""
    if len(mu) % 2 or not strict(mu):
        return (split_moments(mu),) * n
    if len(mu) == 2:
        low = (R(1), ())
        last = R(0)
    else:
        low = split_moments(mu[:-1])
        delta, side = low
        last = -delta * series(*transfer(side), len(mu))[-1]
    check(last < mu[-1], "Strict final Schur complement")
    raised = mu[-1] + (n - 1) * (mu[-1] - last)
    high = split_moments(mu[:-1] + (raised,))
    return (low,) * (n - 1) + (high,)


def worst(n, L):
    if not isinstance(n, int) or not isinstance(L, int) or n < 2 or L < 2:
        raise ValueError("n,L must be integers >= 2")
    return n + int(n == 2) if L == 2 else n * ((L + 1) // 2) + int(L % 2 == 0)
