"""Exact endpoint comparison at F=1/2, S=1/4 and a five-state construction.

The physical optimum is above the forward endpoint for this shortest ring.
All decision signs and the rates returned by rounded_example use rational
arithmetic. The latter are an approximation to the analytic existence proof.
"""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))

from budget import Box
from realize import check, rational


def root_polynomial(x):
    return x**6 - 2 * x**5 - x**4 + 40 * x**3 - 145 * x * x - 6 * x + 5


def level_cost(x):
    """The positive side of this polynomial is below the size transition."""
    return (
        ((((4096 * x + 7366656) * x - 1557057792) * x + 10867450624) * x - 165069540624) * x
        - 80044676376
    ) * x + 46364182849


def below(k):
    """Strict upper endpoint at fixed noise and third ratio. Require K>=1/4."""
    k = rational(k)
    if k < Q(1, 4):
        raise ValueError("This comparison requires K>=1/4")
    return k < Q(35, 100) and level_cost(k) > 0


def bisect_zero(fun, lo, hi, steps):
    sign = 1 if fun(lo) < 0 else -1
    check(sign * fun(lo) < 0 < sign * fun(hi), "root bracket")
    for _ in range(steps):
        mid = (lo + hi) / 2
        v = sign * fun(mid)
        if v < 0:
            lo = mid
        elif v > 0:
            hi = mid
        else:
            return Box(mid, mid)
    return Box(lo, hi)


def constants(r):
    c = (r**4 - 2 * r**3 - 12 * r**2 + 32 * r - 17) / (2 * (r**4 - r**3 - 12 * r**2 + 20 * r - 9))
    d = (c - Q(1, 2)) * r**2 + (c - 1) * (Q(5, 4) - 2 * r)
    return c, d


def threshold(bits=120):
    r = bisect_zero(root_polynomial, Q(".1697091"), Q(".1697092"), bits)
    return 6 * constants(r)[1] + Q(1, 4)


def h(t):
    return (t - 1) ** 2 / (2 * Q(t) if isinstance(t, int) else 2 * t)


def cost(t, r):
    a = Q(1, 2) + h(t)
    return a * r * r + h(t) * (Q(5, 4) - 2 * r)


def cubic(z, t, r, plus):
    lam = t if plus else Q(1) / t
    g = h(t)
    a = Q(1, 2) + g
    return (
        z**3
        - 2 * (r + lam) * z * z
        + (r * r + 2 * lam * (2 * r + a)) * z
        - 2 * lam * (r * r + 2 * a * r - g)
    )


def rounded_example(k="17/50", bits=125, epsilon=Q(1, 10**22)):
    """Rational five-state rates on the upper part of the size-five interval.

    This uses the two selected spectral roots in the short-ring proof.
    The default K=0.34 is larger than the forward endpoint.
    """
    k = rational(k)
    eps = rational(epsilon)
    if k < Q(".336") or not below(k) or eps <= 0 or bits < 90:
        raise ValueError("Use 0.336<=K<K_e, positive epsilon and at least 90 bits")
    # Increase the working precision until the rational target separates
    # from the algebraic endpoint, retaining guard bits for root isolation.
    while threshold(bits - 40).lo <= k:
        bits *= 2
    r0 = bisect_zero(root_polynomial, Q(".1697091"), Q(".1697092"), bits).middle()
    c0, _ = constants(r0)
    t0 = bisect_zero(lambda t: 1 + h(t) - c0, Q("1.04761"), Q("1.04762"), bits).middle()

    def pole(t):
        return r0 + (t - t0) / 2

    t = bisect_zero(lambda t: 6 * cost(t, pole(t)) + Q(1, 4) - k, t0 - Q(".01"), t0, bits).middle()
    r = pole(t)

    def double_root(lam):
        # The repeated roots of the two cubics at the limiting point.
        A = -2 * (r0 + lam)
        B = r0 * r0 + 2 * lam * (2 * r0 + c0 - Q(1, 2))
        C = -2 * lam * (r0 * r0 + 2 * (c0 - Q(1, 2)) * r0 - c0 + 1)
        return (9 * C - A * B) / (2 * (A * A - 3 * B))

    x = bisect_zero(lambda z: cubic(z, t, r, True), r, double_root(t0), bits).middle()
    y = bisect_zero(lambda z: cubic(z, t, r, False), double_root(1 / t0), Q(2), bits).middle()
    check(0 < r < x < y, "interlacing")
    B = (1 / (x - r) - 1 / (y - r)) / 2
    d = (1 / (x - r) + 1 / (y - r)) / 2
    a = Q(1, 2) + h(t)
    gap = (t - 1 / t) / 2
    slope = 2 * (r * r + 2 * a * r - h(t)) / (gap * r * r)
    C2 = ((d + 1 / r) ** 2 - B * B) / (2 * B * slope)
    tilt = (t + 1) / (t - 1)
    v0 = (d / tilt + B) / (d * d - B * B)
    v1 = (B / tilt + d) / (d * d - B * B)
    edges = [
        (0, 1, B * v1 / (eps * v0), 0),
        (1, 0, B * v0 / (eps * v1), 0),
        (1, 2, 1 / (eps * v1), 0),
        (2, 1, C2 * v1, 0),
        (2, 0, C2 * tilt * v0, 1),
        (0, 2, 1 / (tilt * eps * v0), -1),
        (0, 3, 1 / (eps * r), 0),
        (3, 0, 1 / r, 0),
        (1, 4, 1 / (eps * r), 0),
        (4, 1, 1 / r, 0),
    ]
    check(all(rate > 0 for _, _, rate, _ in edges), "strictly positive rates")
    return 5, [(i, j, 2 * rate, mark) for i, j, rate, mark in edges]


def moderate_equation(p):
    """Equation for a symmetric five-state witness with all rates between 1/5 and 600."""
    a, b, c = Q(1963, 7836), -Q(1, 3918), -Q(5377, 3134400)
    J, L, V = Q(585, 653), Q(1807, 1959), Q(507, 653)
    w = 1 - 2 * p
    H = (J * p * p + 2 * L * p * w - a) / 2
    x = J * p + L * w + (b - V * p * p * w) / (2 * H)
    return 2 * H * (x * (V * p * p * w - b) + J * H**2 - 2 * H * V * p * w - c), H, x


def moderate_example(bits=120):
    """Exact isolating interval and rounded rational graph for K=17/50.

    For exact algebraic rates, use the unique p in the given interval
    satisfying moderate_equation(p)[0]=0 instead of the midpoint.
    """
    bracket = bisect_zero(lambda p: moderate_equation(p)[0], Q(".31075"), Q(".31076"), bits)
    p = bracket.middle()
    _, H, x = moderate_equation(p)
    h = H / x
    mass = [p - h, p - h, 1 - 2 * p]
    flux = (Q(1, 10), Q(1, 14), Q(1, 14))
    edges = []
    for i, q in enumerate(flux):
        j = (i + 1) % 3
        edges.extend(
            (
                (i, j, 1 / ((1 - q) * mass[i]), int(i == 2)),
                (j, i, q / ((1 - q) * mass[j]), -int(i == 2)),
            )
        )
        if i < 2:
            edges.extend(((i, i + 3, h / (x * mass[i]), 0), (i + 3, i, 1 / x, 0)))
    return bracket, edges


if __name__ == "__main__":
    a = threshold()
    check(Q(".34250225084898") < a.lo < a.hi < Q(".34250225084899"), "endpoint")
    print("The five-state threshold is strictly between 0.34250225084898 and 0.34250225084899.")
    p, edges = moderate_example()
    print("The exact root p lies between", p.lo, "and", p.hi)
    print("Source, target, rate, signed count for the midpoint approximation")
    for i, j, r, mark in edges:
        print(i, j, format(float(r), ".12g"), mark)
