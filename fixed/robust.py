"""Certified absolute perturbation boxes for the first identifying orders.

Each test excludes smaller graphs throughout an input box. A nearby fit
at the reference dimension is not asserted. Decisions are rational.
"""

from fractions import Fraction as R
from functools import cache
from math import factorial
import sympy as sp

from invisible import C, list_at
from budget import Box, interval as box
from stability import GRID, outer, upper, certify
from drive import root_interval
from realize import check

FREE = R(1, 10**17)
ALL = R(2, 10**11)


def mult(a, b, L):
    return [outer(sum(a[k] * b[j - k] for k in range(j + 1))) for j in range(L + 1)]


@cache
def coefficients(L, rad):
    """Powers of the unit-mean scaled cumulant generating function."""
    obs = [box(x, rad) for x in list_at(1, L)]
    la = [box(0), box(1)] + [
        outer((obs[i - 2] if i == 2 or i % 2 else obs[i - 2] * obs[0]) / factorial(i))
        for i in range(2, L + 1)
    ]
    powers = [[box(1)] + [box(0)] * L, la]
    for _ in range(2, L + 1):
        powers.append(mult(powers[-1], la, L))
    return powers


def precondition(M, b=None):
    """Certify nonsingularity by a weighted row-sum bound. Optionally solve."""
    n = len(M)
    mid = sp.Matrix([[t.middle() for t in row] for row in M])
    sign = int(sp.sign(mid.det()))
    check(abs(sign) == 1, "nonsingular center")
    Z = [[R(y) for y in row] for row in mid.inv().tolist()]

    def radius(t):
        return (t.hi - t.lo) / 2

    def up(x):
        return R(-((-GRID * x) // 1), GRID)

    A = [[up(sum(abs(v[j]) * radius(M[j][k]) for j in range(n))) for k in range(n)] for v in Z]
    weights = [R(1)] * n
    for _ in range(12):
        bound = [up(sum(x * y for x, y in zip(v, weights, strict=True))) for v in A]
        alpha = max(x / y for x, y in zip(bound, weights, strict=True))
        if alpha < 1:
            break
        scale = max(bound)
        weights = [up(max(k, R(1, 10**70)) / scale) for k in bound]
    check(alpha < 1 and min(weights) > 0, "weighted comparison")
    if b is None:
        return sign
    # A center solution and componentwise residual bound.
    center = [sum(x * y.middle() for x, y in zip(v, b, strict=True)) for v in Z]
    debt = [
        up(
            sum(abs(v[k]) * radius(b[k]) for k in range(n))
            + sum(a * abs(x) for a, x in zip(u, center, strict=True))
        )
        for v, u in zip(Z, A, strict=True)
    ]
    cap = up(max(x / y for x, y in zip(debt, weights, strict=True)) / (1 - alpha))
    error = [up(y * cap) for y in weights]
    for _ in range(10):
        error = [
            up(x + sum(a * y for a, y in zip(v, error, strict=True)))
            for v, x in zip(A, debt, strict=True)
        ]
    return [outer(box(x, y)) for x, y in zip(center, error, strict=True)]


def arbitrary(radius=ALL):
    """Order twelve. A cubic leading coefficient must be negative."""
    L = 12
    pw = coefficients(L, radius)
    cols = pw[1:6] + [
        mult(pw[j], [box(0)] + [box(-R(s**i, factorial(i))) for i in range(1, L + 1)], L)
        for s in (1, -1)
        for j in range(4)
    ]
    rows = [[v[j] for v in cols] for j in range(1, L + 1)]
    v = precondition([row[:-1] for row in rows], [-row[-1] for row in rows])
    check(R("-.152") < v[8].lo <= v[8].hi < R("-.075"), "opposite leading signs")
    return v[8]


def moment_boxes(n, f, L, radius):
    """Triangular deconvolution of the fixed-period moment transform."""
    powers = coefficients(L, radius)
    seq = [box(0)]
    for j in range(1, L + 1):
        rhs = (box(1) if j % 2 else f) / (factorial(j) * n ** (j - 1 if j % 2 else j - 2))
        seq.append(outer(rhs - sum(seq[k] * powers[k][j] for k in range(1, j))))
    return [(-1) ** i * x for i, x in enumerate(seq[1:])]


def drive_matrix(L, radius, w):
    """Columns for H(lambda) - [sinh(theta)+c cosh(theta)] D(lambda)."""
    pw = coefficients(L, radius)
    c = box(C) + w
    d = [outer((box(1) if i % 2 else c) / factorial(i)) for i in range(L + 1)]
    cols = pw[:7] + [[-v for v in mult(pw[i], d, L)] for i in range(4)]
    return list(zip(*cols, strict=True))


def disc_upper(data):
    """A mean-value bound preserving cancellation in the cubic discriminant."""
    a, b, c, d = data
    A, B, C0, D = [x.middle() for x in data]
    val = B**2 * C0**2 - 4 * A * C0**3 - 4 * B**3 * D - 27 * A**2 * D**2 + 18 * A * B * C0 * D
    grad = [
        -4 * c**3 - 54 * a * d * d + 18 * b * c * d,
        2 * b * c * c - 12 * b * b * d + 18 * a * c * d,
        2 * b * b * c - 12 * a * c * c + 18 * a * b * d,
        -4 * b**3 - 54 * a * a * d + 18 * a * b * c,
    ]
    return val + sum(upper(g) * (v.hi - v.lo) / 2 for g, v in zip(grad, data, strict=True))


def free_drive(radius=FREE):
    """Exclude six-state single cycles at all drives through order ten."""
    from stability import det

    # Period two fails even in the infinite-driving closure.
    mu = moment_boxes(2, box(R(1, 2)), 4, radius)
    check((mu[1] * mu[3] - mu[2] ** 2).hi < 0, "period two")
    cut = C + R(1, 10**6)
    q = (cut - 1) / (cut + 1)
    u = Box(*root_interval(q, 6, 110))
    mu = moment_boxes(6, (1 + u) / (6 * (1 - u)), 7, radius)
    check(det([mu[1 + j : 4 + j] for j in range(3)]).hi < 0, "period six at the cut")
    w = R("1.2646408964482188e-9")
    width = R("1e-13")
    pts = [R("-1e-15"), R("1e-15"), w - width, w + width, R("2e-5"), R("4e-5"), R(".17"), R(".20")]
    signs = [precondition(drive_matrix(10, radius, t)) for t in pts]
    check(signs == [-1, 1, 1, -1, -1, 1, 1, -1], "quartic signs")
    # Second interval. Fix the quadratic denominator coefficient to one.
    mat = drive_matrix(9, radius, Box(pts[2], pts[3]))
    sol = precondition([v[:9] + v[10:] for v in mat], [-v[9] for v in mat])
    sol.insert(9, box(1))
    disc = disc_upper(sol[7:])
    check(disc < R("-.001"), "the cubic denominator cannot be real-rooted")
    # First interval. Apply the independent nine-coefficient box.
    check(radius <= R(1, 10**15) and C + pts[0] > 1, "small drive interval")
    certify()
    return disc


if __name__ == "__main__":
    print("Twelve coefficients, absolute radius", ALL, "upper sign", float(arbitrary().hi))
    print(
        "Ten coefficients, absolute radius", FREE, "discriminant upper bound", float(free_drive())
    )
