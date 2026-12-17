"""Test a return-time benchmark and concentrate a slow pole on one site.

All arithmetic, including comparisons to the generally algebraic optimal
uniform time, uses rational numbers. The construction takes an explicit
two-sided perturbation of an identical local rule. Its output determines
the target list, as in the concentration argument of the manuscript.
"""

from fractions import Fraction as R

import drive
from cycle import strict, target
from generator import count, solve
from realize import check, hankel, rational, solve_pos


def inner(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def dot_inverse(H, v):
    return inner(v, solve_pos(H, v))


def above(n, f, data, cap, x):
    """Is x strictly above the best uniform time for this strict even list?

    A cap on ring sites only is tested. The function checks x H_delta-K
    for positive definiteness by a Schur complement, then eliminates delta
    with the inverse-moment constraint.
    """
    from kinetics import root_bounds

    f, cap, x = map(rational, (f, cap, x))
    data = tuple(data)
    d = (len(data) + 1) // 2
    mu = drive.inverse_moments(n, f, data)
    if len(mu) != 2 * d or not strict(mu):
        raise ValueError("Use a strict even list")
    limit = root_bounds(n, f, data)
    if cap <= limit.ring_escape:
        raise ValueError("Cap at or below the rate infimum")
    if x <= 0:
        return False
    v = [x * mu[i] - mu[i + 1] for i in range(2 * d - 1)]
    try:
        c = dot_inverse(hankel(v, d - 1, 2), v[1:d])
    except ValueError:
        return False
    delta = (v[0] - c) / x
    if delta <= 0:
        return False
    if delta >= limit.zero_mass:
        return True
    J = dot_inverse(hankel(mu, d, 1), [1 - delta, *mu[1:d]])
    return cap * delta > n * n * f + J


def split(n, f, d, low, T, w):
    """Split an identical local rule, keeping all root exits equal.

    low is a list of (time, weight). T and w are the slow time and its
    initial local weight. d is the atom at zero. The input weights sum to
    one, and the modified site weights include the factor 1/n in the graph.
    """
    f, d, T, w = map(rational, (f, d, T, w))
    low = tuple((rational(x), rational(b)) for x, b in low)
    m = len(low)
    q = drive.from_f(n, f)
    if (
        T <= 0
        or w <= 0
        or d <= 0
        or d + w + sum(b for x, b in low) != 1
        or any(not 0 < x < T or b <= 0 for x, b in low)
        or len({x for x, b in low}) != m
    ):
        raise ValueError("A positive normalized rule with distinct nodes is required")
    t = (R(0), *(x for x, b in low), T)
    masses = (d, *(b for x, b in low), w)
    J = sum(b / x for x, b in low) + w / T
    B = (n * n * f + J) / d
    equations = [[x**j for x in t] for j in range(m)] + [[B, *(-1 / x for x in t[1:])]]
    z = solve([row[:-1] for row in equations], [-row[-1] for row in equations]) + [R(1)]
    check(all(inner(row, z) == 0 for row in equations), "redistribution")
    amplitude = w * inner([x**m for x in t], z)
    beta = ((1 + q) / (1 - q) - f) / 2
    mu = [inner([x**i for x in t], masses) for i in range(2 * m + 2)]
    mu[-1] += beta * amplitude**2
    data = drive.observations(n, f, mu)
    local = [
        [r + factor * w * v for r, v in zip(masses, z, strict=True)]
        for factor in [-1] * (n - 1) + [n - 1]
    ]
    if any(min(row[:-1]) <= 0 or row[-1] < 0 for row in local):
        raise ValueError("Not enough mass at the lower nodes")
    check(sum(map(sum, local)) == n, "total stationary mass")
    u = (n * f - 1) / (n * f + 1)
    edges = []
    nxt = n
    for i, row in enumerate(local):
        j = (i + 1) % n
        edges.extend(
            [
                (i, j, n / ((1 - u) * row[0]), int(j == 0)),
                (j, i, n * u / ((1 - u) * local[j][0]), -int(j == 0)),
            ]
        )
        for x, b in zip(t[1:], row[1:], strict=True):
            if b:
                edges.extend([(i, nxt, b / (x * row[0]), 0), (nxt, i, 1 / x, 0)])
                nxt += 1
    check(nxt == n * (m + 1) + 1, "concentrated size")
    return (nxt, tuple(edges)), B, data


def audit(extended=False):
    tests = 0
    for n in (2, 3, 6) if extended else (3,):
        f = R(2, n)
        q = drive.from_f(n, f)
        beta = ((1 + q) / (1 - q) - f) / 2
        for m in range(5 if extended else 3):
            p = 2 * m + 1
            T = R(10**6)
            w = 1 / T**p
            d = 1 - w if not m else R(1, 3)
            low = [(j + 1, (1 - d - w) / m) for j in range(m)]
            graph, B, data = split(n, f, d, low, T, w)
            size, edges = graph
            check(count(*graph, p + 1) == target(data), "redistributed cumulants")
            exits = [sum(r for i, j, r, s in edges if i == h) for h in range(size)]
            check(exits[:n] == [B] * n and max(exits) == B and min(exits) == 1 / T, "exit ceiling")
            check(not above(n, f, data, B, T), "uniform comparison")
            # The slow atom has weight T^-p. The last excess tends to one.
            for factor in (R(999, 1000), R(1001, 1000)):
                y = T + factor * beta / T**p
                check(above(n, f, data, B, y) == (factor > 1), "first correction")
            # Reverse the single observation change. The original equal-site
            # rule has best uniform time exactly T, including when m=0.
            mu = tuple(
                sum(b * x**j for x, b in low) + w * T**j + (d if not j else 0)
                for j in range(p + 1)
            )
            original = drive.observations(n, f, mu)
            check(
                not above(n, f, original, B, T) and above(n, f, original, B, T + R(1, 10**60)),
                "exact equality",
            )
            tests += 1
    print(tests, "concentrated graphs with exact uniform comparisons through order", 2 * m + 2)


if __name__ == "__main__":
    audit(True)
