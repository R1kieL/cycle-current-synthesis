"""Quantitative perturbations of all order-six exclusions."""

from fractions import Fraction as R
from math import comb, lcm
from functools import cache
import json

from robust import coefficients, moment_boxes
from budget import interval as box, Box
from stability import GRID, outer, upper, contacts
from drive import root_interval
from invisible import Q, SCALE
from detection import basis, unit
from sixth_order import region, planes, dot, LEVELS, split, DIR
from realize import check


def radical(n, radius):
    return Box(root_interval(Q - radius, n, 252)[0], root_interval(Q + radius, n, 252)[1])


def phase_data(radius):
    """Construct a polytope containing every candidate denominator.

    All constraints use the same normalized denominator as the exact
    check. A uniform expansion about the reference covers changes in
    all four slope-probe inequalities and the leading-coefficient bound.
    """
    root = radical(2, radius)
    zeta = outer(2 * root / (1 - box(Q, radius)))
    c = outer((1 + box(Q, radius)) / (1 - box(Q, radius)))
    check(coefficients(6, radius)[1][2].hi * 2 < ((1 + root) / (2 * (1 - root))).lo, "no pair")
    pw = coefficients(6, radius)
    p = []
    from math import factorial

    for j in range(7):
        val = (c if j % 2 == 0 else box(1)) / factorial(j)
        p.append(outer(val - sum(p[i] * pw[i][j] for i in range(j))))

    def block(n):
        r = radical(2 * n, radius)
        a, b = outer((1 + r * r) / (2 * r)), outer((1 - r * r) / (2 * r))
        return a, b, moment_boxes(n, outer(a / (n * b)), 6, radius)

    def support(x, M):
        import sympy as sp

        # Trial polynomial, fixed rationally while inputs vary.
        A = sp.Matrix([[t.middle() for t in row] for row in M])
        v = [R(r) for r in A.inv() * sp.Matrix([e.middle() for e in x])]
        return outer(2 * dot(v, x) - dot(v, [dot(row, v) for row in M]))

    def gauss(mu, t, size, offset):
        x = mu[offset : offset + size]
        M = [
            [mu[j + i + offset] + t * mu[j + i + offset + 1] for i in range(size)]
            for j in range(size)
        ]
        return support(x, M)

    A, B, m = block(3)
    delta = outer(1 - support(m[1:3], [[m[2], m[3]], [m[3], m[4]]]))
    check(delta.lo > 0, "positive upper bound")
    near = []
    v = outer(4 * zeta * (delta * B / 3) ** 3)
    near.append([outer(int(j == 3) * v - p[6 - j]) for j in range(4)])
    for t in (1, 5):
        bot = outer(A + B * gauss(m, t, 3, 0) * t / 3)
        top = outer(A + B * (1 - t * gauss(m, t, 2, 1)) * t / 3)
        check(bot.lo > 1 and top.lo > 1, "Chebyshev arguments")
        for sign, y in ((1, bot), (-1, top)):
            cap = outer(zeta * (4 * y**3 - 3 * y))
            near.append(
                [
                    outer(sign * t**j * (sum(p[i] * t**i for i in range(7 - j)) - cap))
                    for j in range(4)
                ]
            )
    orig, faces = region()
    center = orig[0]
    factors = []
    from sixth_order import input_series

    for j, (old, current) in enumerate(zip(planes()[4:], near, strict=True)):
        if not j:
            den = -input_series()[6] / old[0]
        else:
            t = 1 if j <= 2 else 5
            den = (-1) ** (j + 1) * input_series()[6] * t**6 / (old[0] - R(old[1], t))
        check(den > 0, "normalization")
        debt = max((t / den - c0).hi for t, c0 in zip(current, old, strict=True))
        factors.append(debt / dot(old, center))
    eps = max(0, max(factors))
    eps = R(-((-eps * GRID) // 1), GRID)
    vertices = [
        tuple(box(x + eps * (x - y)) for x, y in zip(v, center, strict=True)) for v in orig
    ]
    A, B, m = block(6)
    arg = outer(A + B * (1 - gauss(m, 1, 2, 1)) / 6)
    check(arg.lo > 1, "period-six Chebyshev argument")
    stop = R("2.273376212")
    check((zeta * (32 * arg**6 - 48 * arg**4 + 18 * arg**2 - 1)).hi < stop, "cap")
    g = [sum(p[: 7 - j]) - stop for j in range(3)]
    check(
        g[1].hi < 0
        and p[5].hi < 0
        and (g[0] + g[1] / 25).lo > 0
        and (g[2] + 21 * g[1] / 4).lo > 0,
        "slope",
    )
    X = outer(-p[6] / p[5])
    Y = outer(-p[4] / p[5])
    check(X.lo > R(1, 25) and Y.lo > R(21, 4), "quadrilateral")
    longer = [
        list(map(box, v))
        for v in [
            (1, R(1, 25), 0, 0),
            (0, R(21, 24), R(1, 6), 0),
            (1, X.hi, 0, 0),
            (0, Y.hi / 6, R(1, 6), 0),
        ]
    ]
    return p, zeta, vertices, faces, eps, longer


def control(points, w, k):
    """Twice a scalar Bezout form in the monomial basis."""
    den = lcm(*(t.denominator for t in points))
    s = [
        sum(a * int(t * den) ** j for a, t in zip(w, points, strict=True)) * den ** (k - 1 - j)
        for j in range(k)
    ]

    def diff(i, j):
        if j < 0:
            return 0
        if i < j:
            return -diff(j, i)
        return sum(s[i - 1 - l] * s[j + l] for l in range(i - j))

    return [[j * diff(i, j - 1) + i * diff(j, i - 1) for j in range(k + 1)] for i in range(k + 1)]


def scale(v):
    """Outward integer endpoints in units of 1/GRID."""
    return (v.lo * GRID) // 1, -((-v.hi * GRID) // 1)


def quadratic(coeff, form):
    """Integer upper matrix for polar form values at pairs of vertices.

    Each row is represented by twice its scaled midpoint and radius.
    Applying the bilinear expansion before taking absolute values avoids
    discarding the signs of the midpoint cross terms.
    """
    arrays = []
    for row in coeff:
        boxes = [scale(v) for v in row]
        arrays.append(([a + b for a, b in boxes], [b - a for a, b in boxes]))
    data = []
    for x, r in arrays:
        m = [dot(row, x) for row in form]
        d = [sum(abs(u) * v for u, v in zip(row, r, strict=True)) for row in form]
        data.append((x, r, m, d))

    def val(i, j):
        x, r, m, d = data[i]
        y, t, w, _ = data[j]
        return (
            dot(m, y)
            + dot(d, t)
            + sum(abs(a) * b for a, b in zip(m, t, strict=True))
            + sum(abs(a) * b for a, b in zip(w, r, strict=True))
        )

    return [[val(i, j) for j in range(len(data))] for i in range(len(data))]


def system(V, p, zeta, name):
    N = [[outer(sum(p[k - j] * v[j] for j in range(min(k, 3) + 1))) for k in range(7)] for v in V]
    D = [[*v, box(0), box(0), box(0)] for v in V]
    corner = name == "triangle"

    @cache
    def field(s):
        if s == 3:
            return [row[:4] for row in D]
        return [
            [outer(a - s * zeta * b) for a, b in zip(n, v, strict=True)]
            for n, v in zip(N, D, strict=True)
        ]

    out = []
    if corner:
        items = [(j, unit(6, i)) for j, i in ((1, 2), (1, 4), (0, 1), (0, 3))]
    else:
        items = []
        for j in range(7):
            h = [scale(v[j])[1] for v in N]
            out.append([[a + b for b in h] for a in h])
    items.extend(json.loads((DIR / (name + ".json")).read_text(encoding="utf-8")))
    for j, w in items:
        check(0 <= j < len(LEVELS) and len(w) == len(basis(LEVELS[j])), "test direction")
        s = LEVELS[j]
        out.append(quadratic(field(s), control(basis(s), w, len(w))))
    return out, field(1), field(-1)


def pair(M, x, y):
    return sum(a * b * M[i][j] for i, a in enumerate(x) if a for j, b in enumerate(y) if b)


def triangulated(V, faces, p, zeta):
    """Reject outer cells. Bound the distance to the common corner in the rest."""
    forms, _, _ = system(V, p, zeta, "triangle")
    tape = iter(map(int, (DIR / "triangle.tree").read_text().split()))
    total = cases = 0
    near = 0
    for face in faces:
        a = [[[M[i][j] for j in face] for i in face] for M in forms]
        diffs = [[x - v for x, v in zip(V[i], V[0], strict=True)] for i in face]
        stack = [[unit(4, i) for i in range(4)]]
        while stack:
            T = stack.pop()
            tag = next(tape)
            if tag < 0:
                check(-tag <= 6, "triangle edge")
                stack.extend(split(T, -tag - 1))
                continue
            total += 1
            check(0 < tag <= len(a), "triangle direction")
            M = a[tag - 1]
            for i, x in enumerate(T):
                for y in T[i:]:
                    if not any(x[1:]) and not any(y[1:]):
                        continue
                    check(pair(M, x, y) < 0, ("lost triangle", face, tag, total))
            if any(not any(x[1:]) for x in T):
                cases += 1
                for x in T:
                    if not any(x[1:]):
                        continue
                    diff = max(upper(dot(v, x)) for v in zip(*diffs, strict=True))
                    mean = dot(M[0], x)
                    check(mean < 0, "central slope")
                    near = max(near, diff * max(M[0][0], 0) / (-2 * mean))
    check(next(tape, None) is None and total == 10471, "full triangle tape")
    return total, cases, near


def long_test(V, p, zeta):
    forms, U, W = system(V, p, zeta, "long")
    cuts = [R(v) for v in json.loads((DIR / "cuts.json").read_text())]

    @cache
    def shifted(idx):
        t = cuts[idx]
        return [
            [
                [
                    scale(sum(comb(i, j) * v * t ** (i - j) for i, v in enumerate(a) if i >= j))
                    for a in M
                ]
                for j in range(7)
            ]
            for M in (U, W)
        ]

    stack = [[unit(4, i) for i in ids] for ids in ((0, 1, 2), (1, 2, 3))]
    total = 0
    for tag in map(int, (DIR / "long.tree").read_text().split()):
        T = stack.pop()
        if tag < 0:
            check(-tag <= 3, "long edge")
            stack.extend(split(T, -tag - 1))
            continue
        total += 1
        if tag < 10000:
            check(0 < tag <= len(forms), "long direction")
            M = forms[tag - 1]
            check(
                all(pair(M, x, y) < 0 for i, x in enumerate(T) for y in T[i:]),
                ("lost long", tag, total),
            )
        else:
            nums = []
            for level in shifted(tag - 10000):
                signs = []
                for v in level:
                    lo, hi = zip(*v, strict=True)
                    positive = min(dot(lo, x) for x in T) > 0
                    check(positive or max(dot(hi, x) for x in T) < 0, ("cut sign", tag, total))
                    signs.append(positive)
                nums.append(sum(a != b for a, b in zip(signs[:-1], signs[1:], strict=True)))
            check(abs(nums[0] - nums[1]) > 1, "cut count")
    check(not stack and total == 1556, "long subdivisions")
    return total


def evaluation(p, zeta, V, near):
    d = [outer(box(v.middle(), near)) for v in V[0]]

    def at(t, sign=0):
        def u(m, k):
            return R(comb(m, k)) * (t - 4) ** (m - k) / SCALE**m if m >= k else R(0)

        D = [outer(sum(di * u(i, k) for i, di in enumerate(d))) for k in range(4)]
        P = [
            outer(
                sum(
                    di * (sum(p[l - i] * u(l, k) for l in range(i, 7)) / zeta - sign * u(i, k))
                    for i, di in enumerate(d)
                )
            )
            for k in range(7)
        ]
        return P, D

    return at


FIXED = R(1, 10**21)


def certify(radius=FIXED):
    """Include absolute input errors in all five ratios and Q itself."""
    check(isinstance(radius, R) and 0 < radius <= FIXED, "radius")
    p, zeta, V, F, eps, longer = phase_data(radius)
    check(eps < R(2, 10**7), "polytope expansion")
    long_test(longer, p, zeta)
    _, central, distance = triangulated(V, F, p, zeta)
    check(central == 263 and distance < R(4, 10**10), "small central region")
    result = contacts(
        evaluation(p, zeta, V, R(4, 10**10)), radius, (".008", ".173", ".048", ".0014")
    )
    check(max(result.rouche) < R(".85") and upper(result.pole) < R(".124"), "contact estimates")
    return eps, distance, result


if __name__ == "__main__":
    factor, dist, certificate = certify()
    print("Sixth-order radius", FIXED)
    print("Radial expansion", float(factor))
    print("Distance to reference coefficients", float(dist))
    print("Central pole magnitude below", float(upper(certificate.pole)))
