"""Sharp worst-case examples and forward-limit certificates at arbitrary order.

The word 'density' refers to the spectral counting difference in the paper.
The exact finite-rate construction is obtained by perturbation in the proof.
"""

from math import factorial, prod, comb
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from realize import check, mul, series, transfer, compose, revert, rational
from cycle import strict, target, ratios, split_moments


def power_data(moments):
    """From ordinary moments M_0,... of the density to (F,S,K,...)."""
    check(moments[0] == 1, "unit mean")
    inv = [Q(0)] + [(-1) ** i * rational(v) for i, v in enumerate(moments)]
    lam = revert(inv, len(inv))
    return ratios([a * factorial(j) for j, a in enumerate(lam[1:], 1)])


def density_moments(data):
    c = target(data)
    v = revert([Q(0)] + [x / factorial(i) for i, x in enumerate(c, 1)], len(c) + 1)
    return tuple((-1) ** j * z for j, z in enumerate(v[1:]))


def jet(data, g, lengths=()):
    """Signed moments of (exp(E/g)-1)/z after removing the bare lengths."""
    moments = density_moments(data)
    leng = tuple(map(rational, lengths))
    coeff = [Q(0)] + [
        (-1) ** (j - 1) * (x - sum((t**j for t in leng), Q(0)) / j) / g
        for j, x in enumerate(moments, 1)
    ]
    exponential = [Q(1, factorial(j)) for j in range(len(coeff))]
    return tuple((-1) ** j * v for j, v in enumerate(compose(exponential, coeff, len(coeff))[1:]))


def forward(data, g, lengths=()):
    """Rational outward rates and positive path rates at zero ring reverse rates.

    The first entries have no side paths. The last g carry the active paths.
    The final site absorbs the excess at even order.
    """
    lengths = tuple(map(rational, lengths))
    if g < 1 or not isinstance(g, int) or g + len(lengths) < 2 or any(t <= 0 for t in lengths):
        raise ValueError("Invalid gate count or lengths")
    mu = jet(data, g, lengths)
    if len(mu) < 3 or not strict(mu):
        raise ValueError("Need strictly positive residual blocks, order at least three")
    size = len(mu)
    low = size if size % 2 else size - 1
    d, side = split_moments([z / mu[0] for z in mu[:low]])
    d *= mu[0]
    answer = [(1 / t, ()) for t in lengths] + [(1 / d, side)] * g
    if size > low:
        seq = series(*transfer(side), size)
        last = -seq[-1] * d
        check(last < mu[-1], "strict shifted Schur complement")
        changed = mu[-1] + (g - 1) * (mu[-1] - last)
        d1, side1 = split_moments([z / mu[0] for z in mu[:-1] + (changed,)])
        answer[-1] = (1 / (d1 * mu[0]), side1)
    return answer


def unidirectional_edges(plan):
    """Return the full zero-reverse limiting graph for a direct derivative check."""
    n = len(plan)
    edges = []
    new = n
    for j, (f, path) in enumerate(plan):
        edges.append((j, (j + 1) % n, f, int(j + 1 == n)))
        k = j
        for a, b in path:
            edges.extend([(k, new, a, 0), (new, k, b, 0)])
            k = new
            new += 1
    return new, edges


def worst(n, L):
    """Worst minimum total size over order-L lists of minimum core length n."""
    if not isinstance(n, int) or n < 2 or not isinstance(L, int) or L < 2:
        raise ValueError("Integer period and order, each at least two")
    return n if L == 2 else n * ((L + 1) // 2) + int(L % 2 == 0)


def fourth_family(n, extra):
    """F=4, mean spectral location 2, central third moment 0 or 1."""
    if n < 2 or extra not in (0, 1):
        raise ValueError("Use n >= 2 and extra in {0,1}")
    s = 24 - Q(2, (2 * n - 1) ** 2)
    return Q(4), s, 4 * s - 48 + 6 * extra


def integer_cuberoot(x):
    """Floor of the cube root of a positive integer."""
    lo, hi = 0, 1 << ((x.bit_length() + 2) // 3)
    while hi - lo > 1:
        m = (hi + lo) // 2
        if m**3 <= x:
            lo = m
        else:
            hi = m
    return lo


def expect_square(roots, mom):
    p = [Q(1)]
    for a in roots:
        p = mul(p, [-a, Q(1)], len(p) + 1)
    return sum(x * y for x, y in zip(mul(p, p, 2 * len(p) - 1), mom, strict=False))


def concentration(n, normalized, h, R):
    """Exact certificate for the required ring and off-ring counts.

    The moments are those of Y=t/R. Disjoint windows are centered at
    1,...,m, with common radius h. Returns the two sides of the strict
    comparison and the certified mass bounds. Negative masses signal
    inconclusive estimates, never a physical negative probability.
    """
    m = (len(normalized) - 1) // 2
    nodes = list(range(1, m + 1))
    B = expect_square(nodes, normalized)
    check(B > 0 and 0 < h < Q(1, 3), "window preconditions")
    lows = []
    terms = []
    for i in nodes:
        rest = [j for j in nodes if j != i]
        plus = prod((abs(i - j) + h for j in rest), start=Q(1))
        minus = prod((abs(i - j) - h for j in rest), start=Q(1))
        low = (expect_square(rest, normalized) - B / h**2) / plus**2
        lows.append(low)
        terms.append(low**3 * minus**2)
    cap = n - Q(1, m) + 1 / (R * h)
    return B * R * R, m * min(terms) / (12 * cap * cap), lows


def sharp_pair(n, m, initial=16):
    """Construct finite rational data forcing (m+1)n and (m+1)n+1 states.

    Orders 2m+1 and 2m+2 use the same lower data. Refinement doubles the
    scale parameter until all strict rational inequalities have passed.
    """
    if any(not isinstance(i, int) for i in (n, m, initial)) or n < 2 or m < 1 or initial < 4:
        raise ValueError("Integer n>=2, m>=1 and initial>=4 required")
    d = initial
    while True:
        # The rounded weights converge to the normalized |P'(i)|^(-2/3).
        raw = [integer_cuberoot(d**3 * comb(m - 1, i) ** 2) for i in range(m)]
        weights = [Q(v, sum(raw)) for v in raw]
        h, R = Q(1, d), d**3
        eps = Q(1, R ** (2 * m + 1))
        widths = [(1 - eps) * a / n for a in weights]
        bands = [(Q(0), eps / n)] + [
            (i * R - z / 2, i * R + z / 2) for i, z in enumerate(widths, 1)
        ]
        moments = tuple(n * sum((b**j - a**j) / j for a, b in bands) for j in range(1, 2 * m + 3))
        scaled = tuple(v / R**j for j, v in enumerate(moments[:-1]))
        lhs, rhs, lows = concentration(n, scaled, h, R)
        if lhs < rhs:
            break
        d *= 2
    limit = m * n * (m + h) * R + 1 + 4 * moments[1]
    large = moments[-1] + limit * moments[-2]
    short = power_data(moments[:-1])
    long = power_data(moments[:-1] + (large,))
    check(short == long[:-1], "common lower data")
    check(large > limit * moments[-2], "last observation")
    for obs in (short, long):
        check(strict(jet(obs, n)), "finite realization in a ring of length n")
    return (
        short,
        long,
        {
            "d": d,
            "R": R,
            "h": h,
            "lhs": lhs,
            "rhs": rhs,
            "masses": lows,
            "bands": bands,
            "limit": limit,
            "weights": weights,
        },
    )


if __name__ == "__main__":
    for n, m in [(2, 1), (3, 2), (20, 2), (10, 3), (4, 5)]:
        a, b, cert = sharp_pair(n, m)
        print(
            n,
            "sites. Orders",
            2 * m + 1,
            2 * m + 2,
            "require totals",
            worst(n, 2 * m + 1),
            worst(n, 2 * m + 2),
            "at d =",
            cert["d"],
        )
