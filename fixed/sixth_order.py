"""A rational cover for the order-six test with Q=1/49.

The certificate contains only integer directions. Their signs are
recomputed here. The choice of directions does not enter the proof.
"""

from fractions import Fraction as R
from functools import cache
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
import json

from sympy import integer_nthroot
from detection import forms, unit
from drive import Pencil
from invisible import list_at, Q, C
from skellam import single
from budget import Box
from stability import det, replace
from realize import check

DIR = Path(__file__).resolve().parent / "certificates"
LEVELS = (1, -1, 3, 0, R(1, 2), -R(1, 2), *(R(i, 8) for i in (1, 3, 5, 7, -1, -3, -5, -7)))


def normalized(row):
    scale = lcm(*(v.denominator for v in row))
    w = tuple(int(a * scale) for a in row)
    d = gcd(*w)
    check(d > 0, "nonzero vector")
    return tuple(x // d for x in w)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def solve(M, b):
    d = det(M)
    return [det(replace(M, i, b)) / d for i in range(len(b))]


def input_series():
    return [C] + [(-1) ** j * w for j, w in enumerate(single(Q, list_at(1, 6)))]


def numerator(v, p):
    return [sum(v[i] * p[j - i] for i in range(min(j, 3) + 1)) for j in range(7)]


def planes():
    """Four denominator signs and five additional linear restrictions."""
    P = Pencil.from_data(3, list_at(1, 6))
    grid = 10**94
    k, _ = integer_nthroot(7 * grid**3, 3)
    root = Box(R(int(k), grid), R(int(k) + 1, grid))
    sh, ch = (root - 1 / root) / 2, (root + 1 / root) / 2
    f = ch / (3 * sh)
    mu = [a + b * f for a, b in zip(P.constant, P.slope, strict=True)]
    basis = [unit(4, i) for i in range(4)]
    num = [numerator(v, input_series()) for v in basis]
    out = list(basis)
    tail = [[mu[i + j + 2] for j in range(2)] for i in range(2)]
    delta = 1 - dot(mu[1:3], solve(tail, mu[1:3]))
    slope = R(12319456, 10**9)
    check((R(7, 24) * 4 * (sh * delta / 3) ** 3).hi < slope, "slope upper bound")
    out.append(normalized([slope * v[3] - a[-1] for v, a in zip(basis, num, strict=True)]))
    for t in (1, 5):

        def value(m, j, t=t):
            A = [[mu[i + l + j] + t * mu[i + l + j + 1] for i in range(m)] for l in range(m)]
            return dot(mu[j : j + m], solve(A, mu[j : j + m]))

        def transform(x, t=t):
            y = ch + sh * t * x / 3
            return R(7, 24) * (4 * y**3 - 3 * y)

        def at(v, t=t):
            return sum(a * t**j for j, a in enumerate(v))

        rounding = 10**32
        lo = R((transform(value(3, 0)).lo * rounding) // 1, rounding)
        hi = R(-((-transform(1 - t * value(2, 1)).hi * rounding) // 1), rounding)
        out.append(normalized([at(a) - lo * at(v) for v, a in zip(basis, num, strict=True)]))
        out.append(normalized([hi * at(v) - at(a) for v, a in zip(basis, num, strict=True)]))
    return out


def intersection(rows):
    def minor(o):
        a, b, c, d, e, f, g, h, i = [t for row in rows for j, t in enumerate(row) if j != o]
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    out = [(-1) ** j * minor(j) for j in range(4)]
    if not sum(out):
        return None
    return normalized(out if sum(out) > 0 else [-t for t in out])


def region():
    from invisible import z, SCALE
    import sympy as sp

    constraints = planes()
    vertices = {}
    for rows in combinations(constraints, 3):
        w = intersection(rows)
        if w is None:
            continue
        v = [dot(w, u) for u in constraints]
        if min(v) >= 0:
            vertices[w] = tuple(i for i, a in enumerate(v) if not a)
    tags = list(vertices.values())
    check(len(tags) == 10 and all(len(t) == 3 for t in tags), "simple polytope")
    D = sp.Poly((4 + SCALE * z) * (2329 * (4 + SCALE * z) ** 2 - 220), z)
    center = tuple(R(D.nth(i) / D.eval(1)) for i in range(4))
    check(all(dot(center, t) > 0 for t in constraints), "interior point")
    V = [center] + [tuple(R(x, sum(w)) for x in w) for w in vertices]
    faces = []
    for k in range(len(constraints)):
        boundary = [i for i, tag in enumerate(tags) if k in tag]
        if len(boundary) < 3:
            continue
        a = b = boundary[0]
        rest = set(boundary[1:])
        while rest:
            c = min(t for t in rest if len(set(tags[t]) & set(tags[b])) == 2)
            if b != a:
                faces.append((0, a + 1, b + 1, c + 1))
            rest.remove(c)
            b = c
        check(len(set(tags[a]) & set(tags[b])) == 2, "close face")
    check(len(faces) == 16, "boundary triangles")
    return V, faces


def certificates(vertices, filename, corner=False, degree=6):
    builder = {}

    def direction(j, v):
        if j not in builder:
            builder[j] = forms(vertices, LEVELS[j], input_series(), degree)
        return builder[j](v)

    out = []
    if corner:
        out = [direction(j, unit(6, i)) for j, i in ((1, 2), (1, 4), (0, 1), (0, 3))]
        check(all(B[0][0] == 0 for B in out), "four tangencies")
    for j, v in json.loads((DIR / filename).read_text(encoding="utf-8")):
        check(
            isinstance(j, int) and 0 <= j < len(LEVELS) and all(isinstance(t, int) for t in v),
            "directions",
        )
        out.append(direction(j, v))
    return out


def split(simplex, k):
    i, j = list(combinations(range(len(simplex)), 2))[k]
    vertices = [tuple(2 * x for x in v) for v in simplex]
    vertex = tuple(x + y for x, y in zip(simplex[i], simplex[j], strict=True))
    A, B = vertices.copy(), vertices.copy()
    A[i] = B[j] = vertex
    return A, B


def rejects(M, T, allow_center):
    for i, a in enumerate(T):
        u = [sum(x * y for x, y in zip(a, col, strict=True) if x) for col in M]
        for j in range(i, len(T)):
            val = sum(x * y for x, y in zip(u, T[j], strict=True) if y)
            if val < 0:
                continue
            if allow_center and i == j and not any(a[1:]) and not val:
                continue
            return False
    return True


def triangle():
    V, F = region()
    P = certificates(V, "triangle.json", True)
    tape = iter(map(int, (DIR / "triangle.tree").read_text().split()))
    leaves = 0
    for face in F:
        mats = [[[B[i][j] for j in face] for i in face] for B in P]
        stack = [[unit(4, i) for i in range(4)]]
        while stack:
            s = stack.pop()
            tag = next(tape)
            if tag < 0:
                check(-tag <= 6, "split index")
                stack.extend(split(s, -tag - 1))
            else:
                check(
                    1 <= tag <= len(P) and rejects(mats[tag - 1], s, True),
                    ("unproved child", face, leaves, tag),
                )
                leaves += 1
    check(next(tape, None) is None, "unused tree")
    return leaves


def long_vertices():
    # An upper bound for H(1)/R(1), simultaneous for periods 4,5,6.
    P = Pencil.from_data(6, list_at(1, 6))
    grid = 10**82
    j, _ = integer_nthroot(7 * grid**6, 6)
    root = Box(R(int(j), grid), R(int(j) + 1, grid))
    s, c = (root - 1 / root) / 2, (root + 1 / root) / 2
    mu = [a + b * c / (6 * s) for a, b in zip(P.constant, P.slope, strict=True)]
    low = mu[1:3]
    A = [[mu[i + k + 1] + mu[i + k + 2] for i in range(2)] for k in range(2)]
    arg = c + s * (1 - dot(low, solve(A, low))) / 6
    cap = R("2.273376212")
    check((R(7, 24) * (32 * arg**6 - 48 * arg**4 + 18 * arg**2 - 1)).hi < cap, "period six cap")
    j = input_series()
    g = [sum(j[: 7 - i]) - cap for i in range(3)]
    check(g[1] < 0 and g[0] > -g[1] / 25 and g[2] > -21 * g[1] / 4, "relaxed lower slope")
    check(j[5] < 0 and -j[6] / j[5] > R(1, 25) and -j[4] / j[5] > R(21, 4), "upper slope")
    return [
        (1, R(1, 25), 0, 0),
        (0, R(21, 4) / 6, R(1, 6), 0),
        (1, -j[6] / j[5], 0, 0),
        (0, -j[4] / j[5] / 6, R(1, 6), 0),
    ]


def five_vertices():
    # Six-site cap from the first five terms works at all shorter periods.
    long_vertices()
    j = input_series()
    cap = R("2.273376212")
    g = [sum(j[: 6 - i]) - cap for i in range(3)]
    check(g[1] > 0 and -g[0] < R(19, 100) * g[1] and -g[2] < R(31, 5) * g[1], "upper")
    check(j[4] > 0 and -j[5] > R(157, 1000) * j[4], "lower when denominator is linear")
    A = Pencil.from_data(3, list_at(1, 5))
    grid = 10**82
    k, _ = integer_nthroot(7 * grid**3, 3)
    root = Box(R(int(k), grid), R(int(k) + 1, grid))
    s, c = (root - 1 / root) / 2, (root + 1 / root) / 2
    mu = [a + b * c / (3 * s) for a, b in zip(A.constant, A.slope, strict=True)]
    H = [[mu[i + v] + mu[i + v + 1] for i in range(2)] for v in range(2)]
    arg = c + s * dot(mu[:2], solve(H, mu[:2])) / 3
    bottom = R("2.2733759515")
    check((R(7, 24) * (4 * arg**3 - 3 * arg)).lo > bottom, "lower")
    g = [sum(j[: 6 - i]) - bottom for i in range(3)]
    check(g[1] > 0 and -g[0] > R(157, 1000) * g[1] and -g[2] > R(59, 10) * g[1], "lower")
    return [
        (1, R(".157"), 0, 0),
        (0, R(59, 60), R(1, 6), 0),
        (1, R(".19"), 0, 0),
        (0, R(31, 30), R(1, 6), 0),
    ]


def longer(degree=6):
    from math import comb

    V = long_vertices() if degree == 6 else five_vertices()
    name = "long" if degree == 6 else "five"
    cuts_name = "cuts.json" if degree == 6 else "five-cuts.json"
    P = []
    nums = [numerator(v, input_series()) for v in V]
    for j in range(degree + 1):
        f = [w[j] for w in nums]
        P.append([[a + b for a in f] for b in f])
    P += certificates(V, name + ".json", degree=degree)
    cuts = [R(s) for s in json.loads((DIR / cuts_name).read_text())]

    @cache
    def derivatives(pos):
        t = cuts[pos]
        out = []
        for s in (-1, 1):
            rows = []
            for k in range(degree + 1):
                vals = []
                for v, u in zip(V, nums, strict=True):
                    g = [a + s * R(7, 24) * b for a, b in zip(u, [*v, 0, 0, 0], strict=True)]
                    vals.append(
                        sum(g[i] * comb(i, k) * t ** (i - k) for i in range(k, degree + 1))
                    )
                rows.append(normalized(vals))
            out.append(rows)
        return out

    def signs(T, pos):
        counts = []
        for level in derivatives(pos):
            seq = []
            for v in level:
                values = [dot(v, w) for w in T]
                if min(values) > 0:
                    seq.append(1)
                elif max(values) < 0:
                    seq.append(-1)
                else:
                    return False
            counts.append(sum(a * b < 0 for a, b in zip(seq[:-1], seq[1:], strict=True)))
        return abs(counts[0] - counts[1]) > 1

    stack = [[unit(4, k) for k in ids] for ids in ((0, 1, 2), (1, 2, 3))]
    count = frequency = 0
    for code in map(int, (DIR / (name + ".tree")).read_text().split()):
        T = stack.pop()
        if code < 0:
            check(-code <= 3, "splitting edge")
            stack.extend(split(T, -code - 1))
        elif code >= 10000:
            check(signs(T, code - 10000), ("phase count", code, T))
            frequency += 1
        else:
            check(
                1 <= code <= len(P) and rejects(P[code - 1], T, False),
                ("longer exclusion", code, T),
            )
            count += 1
    check(not stack, "complete cover")
    return count, frequency


if __name__ == "__main__":
    print("Fifth order", longer(5))
    print("Triangle", triangle())
    print("Longer periods", longer())
