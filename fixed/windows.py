"""Finite certificates for sharp state budgets at any prescribed drive.

Use q = exp(-A) and rational input moments. Tail and disjoint-window
bounds apply to all competing periods. They require no choice of topology
and no upper bound on rates.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import comb, prod
from sympy import integer_nthroot

from drive import bias, root_interval, from_f, observations, spectral
from realize import rational, check


def variance(q, h):
    """Rational bounds on T_h(A/2) for positive integer h."""
    q = bias(q)
    if not isinstance(h, int) or h < 1:
        raise ValueError("Need a positive integer height")
    bits = 80
    while True:
        lo, hi = root_interval(q, h, bits)
        if hi < 1:
            return kernel(lo, h), kernel(hi, h)
        bits *= 2


def kernel(root, h):
    """T_h evaluated in terms of root = exp(-A/h)."""
    return (R(1, 12) + root / (1 - root) ** 2) / (h * h)


def local_lower(q, n, m, delta, bits):
    """Strict rational lower bound at h=n-1/(2m), half-affinity A/2+delta."""
    q = bias(q)
    check(0 < delta < R(1, 2), "localization error")
    h = R(n) - R(1, 2 * m)
    val = (q * (1 - 2 * delta)) ** h.denominator
    u, _ = root_interval(val, h.numerator, bits)
    return kernel(u, h)


def highest(q):
    """Rational upper bound on coth(A/4)."""
    q = bias(q)
    _, b = root_interval(q, 2)
    if b >= 1:
        return (1 + 3 * q) / (1 - q) + 1
    return (1 + b) / (1 - b)


def multiply(p, t):
    """Polynomial coefficients in increasing order, multiplied by X-t."""
    return [a - t * b for a, b in zip([R(0), *p], [*p, R(0)], strict=True)]


def vanishing(m, skip=0):
    u = [R(1)]
    for i in range(1, m + 1):
        if i != skip:
            u = multiply(u, i)
    return u


def square(p, mu):
    return sum(a * b * mu[i + j] for i, a in enumerate(p) for j, b in enumerate(p))


@dataclass(frozen=True)
class Certificate:
    n: int
    m: int
    q: R
    scale: R
    width: R
    masses: tuple
    lhs: R
    rhs: R
    support: R

    @property
    def proves(self):
        return min(self.masses) > 0 and self.lhs < self.rhs


def certify(q, n, m, moments, scale, width):
    """A successful test forces n attachment sites AND mn hidden states.

    The moments are the first 2m+1 ordinary moments of the spectral
    counting density, recovered from the observed cumulants by spectral().
    At exactly mn hidden states the support is bounded by cert.support.
    """
    q = bias(q)
    R0, h = rational(scale), rational(width)
    if not isinstance(n, int) or n < 2 or not isinstance(m, int) or m < 1:
        raise ValueError("Use n>=2, m>=1")
    if not R0 > 0 or not 0 < h < R(1, 5):
        raise ValueError("Use positive scale and 0 < width < 1/5")
    delta = 1 / (R0 * h)
    if not delta < R(1, 2 * m):
        raise ValueError("Increase the scale to separate the windows")
    mu = tuple(rational(x) / R0**j for j, x in enumerate(moments))
    if len(mu) < 2 * m + 1 or mu[0] != 1:
        raise ValueError("Need at least 2m+1 moments with initial term one")
    cost = square(vanishing(m), mu)
    floors = []
    weights = []
    for i in range(1, m + 1):
        gaps = [abs(i - j) for j in range(1, m + 1) if j != i]
        lower = (square(vanishing(m, i), mu) - cost / h**2) / prod((g + h) ** 2 for g in gaps)
        floors.append(lower)
        weights.append(lower**3 * prod((g - 2 * h) ** 2 for g in gaps))
    lower = local_lower(q, n, m, delta, max(80, 2 * R0.numerator.bit_length()))
    return Certificate(
        n,
        m,
        q,
        R0,
        h,
        tuple(floors),
        R0**2 * cost,
        m * min(weights) * lower,
        R0 * (m + 2 * h) + highest(q),
    )


def reference(n, m, f, d):
    """Radau input. Dyadic-scale rounding is unnecessary for the weights."""
    f = rational(f)
    W = d**3
    eps = R(1, W**3)
    raw = [int(integer_nthroot(d**3 * comb(m - 1, i) ** 2, 3)[0]) for i in range(m)]
    ratios = [R(v, sum(raw)) for v in raw]
    w = [(1 - eps) * v for v in ratios]
    locations = [W * i - f * a / 2 for i, a in enumerate(w, 1)]
    if min(locations) <= 0:
        raise ValueError("Increase d to get positive nodes")
    mu = [R(1)] + [
        sum(a * x**j for a, x in zip(w, locations, strict=True)) for j in range(1, 2 * m + 2)
    ]
    return tuple(mu)


def sharp_pair(n, m, f=None):
    """Odd and even lists with sharp worst totals and a common prefix.

    Rational f>1/n fixes Q exactly. The d search terminates by the
    centered window limit. Verification uses only the finite inequality.
    """
    if not isinstance(n, int) or n < 2 or not isinstance(m, int) or m < 1:
        raise ValueError("Use n>=2, m>=1")
    f = R(2, n) if f is None else rational(f)
    q = from_f(n, f)
    d = 8
    while d * d <= 2 * m or 2 * d**3 <= f:
        d *= 2
    while True:
        raw = reference(n, m, f, d)
        base = observations(n, f, raw)
        mu = spectral(base)
        cert = certify(q, n, m, mu, d**3, R(1, d))
        if cert.proves:
            break
        d *= 2
    # Increasing the last odd-indexed moment has unit effect on the
    # corresponding spectral moment and leaves all lower moments fixed.
    high = raw[-1] + cert.support * mu[-2] + 1
    even = observations(n, f, (*raw[:-1], high))
    odd = base[:-1]
    check(odd == even[:-1] and spectral(even)[-1] > cert.support * mu[-2], "last moment")
    return odd, even, cert


if __name__ == "__main__":
    for n, m, f in [(2, 1, 1), (3, 2, 1), (7, 3, None), (4, 4, None), (2, 5, 5)]:
        low, high, c = sharp_pair(n, m, f)
        print(
            "Ring",
            n,
            "orders",
            len(low) + 1,
            len(high) + 1,
            "scale",
            c.scale,
            "totals",
            n * (m + 1),
            n * (m + 1) + 1,
            "strict",
            c.proves,
        )
