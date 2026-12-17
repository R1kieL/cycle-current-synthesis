"""Exact low-order separation for the seven-state example.

All decisions replay finite rational certificates. The search that
suggested the directions in certificates/seven.json is unnecessary.
"""

from fractions import Fraction as R
from functools import cache
from math import lcm, gcd
from pathlib import Path
import json

import sympy as sp

from invisible import SCALE, Q, C, list_at
from drive import shortest
from skellam import single
from realize import check


def basis(level):
    if level == 3:
        return tuple(map(R, (-7, -5, -2)))
    return tuple((R(t) - 4) / SCALE for t in (-3, -2, "-1/2", "1/2", 2, 3))


def derivative(v):
    return [j * x for j, x in enumerate(v) if j]


def values(v, nodes):
    return [sum(a * t**j for j, a in enumerate(v)) for t in nodes]


def forms(vertices, level, series, degree=6):
    # In each polynomial coefficient, sum over the three vertices
    # with the barycentric coordinates. Store the polar form.
    nodes = basis(level)
    if level != 3:
        nodes = nodes[:degree]
    cache = []
    for d in vertices:
        h = [sum(series[k - i] * d[i] for i in range(min(k, 3) + 1)) for k in range(degree + 1)]
        v = (
            d
            if level == 3
            else [
                a - level * R(7, 24) * b
                for a, b in zip(h, [*d, *([0] * (degree - 3))], strict=True)
            ]
        )
        cache.append([values(k, nodes) for k in (v, derivative(v), derivative(derivative(v)))])

    def matrix(m, n):
        a, b, c = cache[m]
        g, h, j = cache[n]

        def at(i, k):
            if i == k:
                return 2 * b[i] * h[i] - a[i] * j[i] - g[i] * c[i]
            return (a[i] * h[k] - b[i] * g[k] + g[i] * b[k] - h[i] * a[k]) / (nodes[i] - nodes[k])

        return [at(i, k) for i in range(len(nodes)) for k in range(len(nodes))]

    pairs = {(i, j): matrix(i, j) for i in range(len(vertices)) for j in range(i + 1)}
    scale = lcm(*(t.denominator for row in pairs.values() for t in row))
    pairs = {k: [int(t * scale) for t in row] for k, row in pairs.items()}

    def build(v):
        check(len(v) == len(nodes), "test direction length")
        dual = [a * b for a in v for b in v]
        P = {k: sum(a * b for a, b in zip(row, dual, strict=True)) for k, row in pairs.items()}
        factor = gcd(*P.values())
        check(factor > 0, "nontrivial certificate")
        return [
            [P[max(m, n), min(m, n)] // factor for n in range(len(vertices))]
            for m in range(len(vertices))
        ]

    return build


def unit(n, i, scale=1):
    return tuple(scale * int(j == i) for j in range(n))


def double(a):
    return tuple(x + x for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def cover(vertices, tests, extreme, depth=9):
    """Replay integer signs over four triangles with a common vertex."""

    def pairing(a, b):
        pairs = [(i, j, v * w) for i, v in enumerate(a) if v for j, w in enumerate(b) if w]
        return [sum(M[i][j] * s for i, j, s in pairs) for M in tests]

    @cache
    def mask(a, b):
        return sum(1 << i for i, w in enumerate(pairing(a, b)) if w < 0)

    def good(a, b):
        if a > b:
            a, b = b, a
        return mask(a, b)

    core = unit(5, 0)

    def inside(b, c, level):
        if level > 24:
            raise ArithmeticError("Unproved central sector")
        ok = extreme & good(core, b) & good(core, c) & good(b, b) & good(b, c) & good(c, c)
        if ok:
            return 1
        p = add(b, c)
        return inside(double(b), p, level + 1) + inside(p, double(c), level + 1)

    exterior = interior = 0
    for j in range(4):
        left = unit(5, j + 1)
        right = unit(5, (j + 1) % 4 + 1)
        start = unit(5, 0, 2**depth - 1)
        interior += inside(add(start, left), add(start, right), 0)
        stack = [(core, left, right, 0)]
        while stack:
            a, b, c, k = stack.pop()
            if k == depth and a[0] == 2**depth:
                continue
            if good(a, a) & good(b, b) & good(c, c) & good(a, b) & good(b, c) & good(a, c):
                exterior += 1
                continue
            check(k < 25, ("Unproved triangle", a, b, c))
            u, v, w = add(a, b), add(b, c), add(a, c)
            stack.extend(
                [
                    (double(a), u, w, k + 1),
                    (double(b), v, u, k + 1),
                    (double(c), w, v, k + 1),
                    (u, v, w, k + 1),
                ]
            )
    mask.cache_clear()
    return exterior, interior


def seven():
    """The normalized degree-three denominator lies in a quadrilateral."""
    data = list_at(1, 7)
    check(shortest(Q, data) == 3, "period two excluded")
    p = [C] + [(-1) ** i * v for i, v in enumerate(single(Q, data))]
    coefficients = [p[7 - i] for i in range(4)]

    def corner(i, j):
        a, b = coefficients[i], coefficients[j]
        check(a * b < 0, "opposite signs")
        return [b / (b - a) if k == i else a / (a - b) if k == j else R(0) for k in range(4)]

    a, b = [i for i, v in enumerate(coefficients) if v > 0]
    e, f = [i for i, v in enumerate(coefficients) if v < 0]
    z = sp.Symbol("z")
    d = sp.Poly((4 + SCALE * z) * (2329 * (4 + SCALE * z) ** 2 - 220), z)
    center = [R(d.nth(j) / d.eval(1)) for j in range(4)]
    check(
        min(center) > 0 and sum(u * v for u, v in zip(center, coefficients, strict=True)) == 0,
        "central equality",
    )
    vertices = [center, corner(a, e), corner(a, f), corner(b, f), corner(b, e)]
    levels = [-1, 1, 3, 0, R(1, 2), R(-1, 2)]
    builds = [forms(vertices, t, p) for t in levels]
    tests = [builds[j](unit(6, i)) for j, i in ((0, 2), (0, 4), (1, 1), (1, 3))]
    check(all(t[0][0] == 0 for t in tests), "central double roots")
    cert = Path(__file__).resolve().parent / "certificates/seven.json"
    for i, v in json.loads(cert.read_text(encoding="utf-8")):
        check(
            isinstance(i, int) and 0 <= i < 6 and all(isinstance(x, int) for x in v), "direction"
        )
        tests.append(builds[i](v))
    return cover(vertices, tests, 15)


def smaller_orders(c, a, data):
    """Exact upper witnesses through orders 4, 6, 7 and the order-eight exclusion."""
    from drive import works
    from unrestricted import equation

    def P(t):
        return sp.Poly(t, c, domain=sp.QQ)

    def block(r, rows):
        return sp.Matrix([[a[4 + r + i - j].as_expr() for j in range(r + 1)] for i in range(rows)])

    def minors(M):
        return [
            P((-1) ** j * M[:, [i for i in range(M.cols) if i != j]].det()) for j in range(M.cols)
        ]

    def witness(r, lo, hi, points, signs):
        left, right = map(sp.Rational, (lo, hi))
        if r < 2:
            eq = P(block(r, r + 1).det())
            check(eq.count_roots(left, right) == 1, "chosen comparison drive")
            next_block = block(r, r + 2)
            check(
                sp.gcd_list([m.as_expr() for m in minors(next_block.T)]) == 1,
                "no smaller-order continuation",
            )
        d = minors(block(r, r)) if r else [P(1)]
        h = [sum(a[i - j] * d[j] for j in range(min(i, r) + 1)) for i in range(4 + r)]

        def certify_sign(expression, sign):
            check(
                sp.sign(expression.eval(left)) == sign
                and sp.sign(expression.eval(right)) == sign
                and (left == right or not expression.count_roots(left, right)),
                "gap sign",
            )

        certify_sign(h[-1] * d[0], 1)
        certify_sign(d[-1] * d[0], 1)
        for t, sign_h, sign_d in zip(points, *signs, strict=True):
            H = sum(value * sp.Rational(t) ** j for j, value in enumerate(h))
            D = sum(value * sp.Rational(t) ** j for j, value in enumerate(d))
            certify_sign(H * d[0], sign_h)
            certify_sign(D * d[0], sign_d)
            if t in (-8, -3):
                certify_sign(H**2 - P(c * c - 1) * D**2, 1)

    pair = equation(2, 3)
    check(
        R(1, 2) < data[0] and pair.H.nth(1) ** 2 < 4 * pair.H.nth(0),
        "no two-state fit through three",
    )
    witness(0, "1.04138824", "1.04138825", [-14, -8, -3, 0], ((-1, 1, -1, 1), (1, 1, 1, 1)))
    witness(
        1,
        "1.03579321",
        "1.03579322",
        [-14, -8, -3, "-1.4", "-1.15", 0],
        ((1, -1, 1, -1, -1, 1), (-1, -1, -1, -1, 1, 1)),
    )
    witness(
        2,
        "1.02",
        "1.02",
        [-14, -8, -3, "-1.4", "-1.26", -1, "-.952", 0],
        ((-1, 1, -1, 1, 1, -1, -1, 1), (1, 1, 1, 1, -1, -1, 1, 1)),
    )
    # Every graph of size <=5 has a padded quadratic denominator.
    eq = P(block(2, 3).det())
    left, right = sp.Rational(C) + sp.Rational("2e-11"), sp.Rational(C) + sp.Rational("3e-11")
    check(
        eq.degree() == 3
        and eq.count_roots(0, 1)
        == eq.count_roots(left, right)
        == eq.count_roots(sp.Rational("1.041668"), sp.Rational("1.041669"))
        == 1,
        "three possible roots",
    )
    d, e, f = minors(block(2, 2))
    disc = e**2 - 4 * d * f
    check(disc.eval(left) < 0 and not disc.count_roots(left, right), "nonreal quadratic")
    cut = C + R(1, 10**6)
    check(not works(5, (cut - 1) / (cut + 1), data[:7]), "free competitor drive cap")
    print("Free single-cycle minima through L=2, 3-4, 5-6, 7, 8-9, 10+ are 2, 3, 4, 5, 6, 7.")


def unknown_drive():
    """Six states can match nine terms at another drive. Ten forbid it."""
    from drive import works
    from cycle import attainable, Pencil
    from pinning import recognize

    data = list_at(1, 10)
    mu = Pencil.from_data(2, data[:3]).at(R(1, 2))
    check(mu[1] * mu[3] < mu[2] ** 2, "strict two-site obstruction")
    check(not attainable(2, None, data[:3]), "no two-site solution, even at free affinity")
    c = sp.Symbol("c")
    poly = lambda f: sp.Poly(f, c, domain=sp.QQ)
    # Two evaluations determine the affine inverse jet.
    ref = single(Q, data)
    other = single(R(1, 3), data)
    a = [poly(c)] + [
        poly((-1) ** j * (w + (c - C) * (v - w) / (2 - C)))
        for j, (w, v) in enumerate(zip(ref, other, strict=True))
    ]
    smaller_orders(c, a, data)
    mat = sp.Matrix([[a[i - j].as_expr() for j in range(4)] for i in range(7, 10)])
    den = [poly((-1) ** i * mat[:, [j for j in range(4) if j != i]].det()) for i in range(4)]
    check(sp.gcd_list([v.as_expr() for v in den]) == 1, "row rank three everywhere")
    num = [sum(a[i - j] * den[j] for j in range(min(i, 3) + 1)) for i in range(7)]
    equation = sum(a[10 - j] * den[j] for j in range(4))
    root = sp.Rational(C)
    low, high = sp.Rational("1.020469784623"), sp.Rational("1.020469784624")
    check(den[-1].degree() == 3 and den[-1].count_roots(low, high) == 1, "weak fit degree drop")

    def sign(P, wanted):
        check(P.count_roots(low, high) == 0 and sp.sign(P.eval(low)) == wanted, "root box sign")

    sign(den[0] ** 2, 1)
    sign(den[0] * num[-1], 1)
    sign(den[0] * den[2], 1)
    # Three polynomial gaps and the two leaf poles. R is quadratic here.
    points = [-600, -30, -8, -3, "-1.5", "-1.4", "-1.06", "-1.025", 0]
    numer = [1, -1, 1, -1, 1, 1, -1, -1, 1]
    denom = [1, 1, 1, 1, 1, -1, -1, 1, 1]
    for t, hs, ds in zip(points, numer, denom, strict=True):
        eval_at = lambda A, t=t: sum(v * sp.Rational(t) ** j for j, v in enumerate(A))
        H, B = eval_at(num), eval_at(den[:3])
        sign(H * den[0], hs)
        sign(B * den[0], ds)
        if t in (-30, -8, -3):
            sign(H**2 - poly(c * c - 1) * B**2, 1)
    # The tenth equation has four real roots. A rational intervention
    # on period six excludes all drives past the following cut.
    cut = C + R(1, 10**6)
    check(not works(6, (cut - 1) / (cut + 1), data[:8]), "period-six drive ceiling")
    left, right = root + sp.Rational("1.264e-9"), root + sp.Rational("1.265e-9")
    check(
        equation.degree() == 4
        and equation.eval(root) == 0
        and equation.count_roots(left, right) == 1
        and equation.count_roots(sp.Rational("1.04169"), sp.Rational("1.04170")) == 1
        and equation.count_roots(sp.Rational("1.226"), sp.Rational("1.227")) == 1,
        "four affinity candidates",
    )
    l, m, n, o = den
    discr = m * m * n * n - 4 * l * n**3 - 4 * m**3 * o - 27 * l * l * o * o + 18 * l * m * n * o
    check(discr.count_roots(left, right) == 0 and discr.eval(left) < 0, "nonreal denominator")
    check(recognize(Q, data, 3).total == 7, "matching drive")
    print("Unknown drive. Nine terms have a six-state fit. Ten require seven.")


def fifth():
    """A six-state fit to five cumulants, certified on the real unit square."""
    h, x = sp.symbols("h x")
    data = list_at(1, 5)
    p = [sp.Rational(25, 7)] + [
        sp.Rational(24, 7) * v * (-1) ** j for j, v in enumerate(single(Q, data))
    ]
    u = [sp.Rational(5, 2), sp.Rational(12, 25), -h, h * x, -h * x**2, h * x**3]
    den = [sum(u[i] * u[j - i] for i in range(j + 1)) - int(j == 0) for j in range(6)]
    v = []
    for j in range(6):
        v.append(
            sp.expand((2 * (p[j] + u[j]) - sum(v[i] * den[j - i] for i in range(j))) / den[0])
        )
    g = sp.Matrix([v[2] * v[4] - v[3] ** 2, v[2] * v[5] - v[3] * v[4]])
    base = {h: sp.Rational(".004989478"), x: sp.Rational(".167853500")}
    width = sp.Rational(1, 10**8)
    square = {h: base[h] + width * h, x: base[x] + width * x}
    J = g.jacobian([h, x]).subs(base)
    err = J.inv() * g.subs(square) / width - sp.Matrix([h, x])

    def norm(e):
        return sum(abs(a) for a in sp.Poly(e, h, x).coeffs())

    check(all(norm(e) < sp.Rational(1, 10) for e in err), "interior self-map")
    check(
        all(norm(e.diff(h)) + norm(e.diff(x)) < sp.Rational(1, 10) for e in err),
        "strict contraction",
    )
    for w in [h, x, u[1] * x - h, -v[2], v[3], v[1] * v[3] - v[2] ** 2]:
        check(w.subs(base) > norm(w.subs(square) - w.subs(base)), "positive leaf")
    return tuple(R(norm(t)) for t in err)


def short_tests():
    from gaps import decide
    from sixth_order import triangle, longer
    from unrestricted import confirm, replay

    data = list_at(1, 7)
    check(decide(3, 0, Q, data[:2]), "bare three")
    check(not decide(3, 0, Q, data[:3]) and decide(4, 0, Q, data[:3]), "four states")
    fifth()
    check(longer(5) == (364, 470), "no five-state model at fifth order")
    check(triangle() == 10471 and longer() == (445, 1111), "no six-state model at sixth order")
    print("Fixed-drive minima at orders 2 through 6 are 3, 3, 4, 6, 7.")
    print("Independent seventh-order cover", seven())
    unknown_drive()
    confirm()
    replay()


if __name__ == "__main__":
    short_tests()
