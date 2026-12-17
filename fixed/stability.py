"""Rational interval certificate excluding at most six states near d=1.

Assume the current ratios and Q=exp(-A) have componentwise ABSOLUTE
errors bounded by the selected radius. This proves only a deterministic
separation. It does not estimate experimental errors or promise feasibility.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations
from math import comb, factorial, isqrt, prod
from invisible import Q, SCALE, R, list_at
from budget import Box, interval as box
from realize import check
import sympy as sp

GRID = 10**75


def outer(v):
    return Box(R((GRID * v.lo) // 1, GRID), R(-((-GRID * v.hi) // 1), GRID))


def upper(v):
    return max(abs(v.lo), abs(v.hi))


def lower(v):
    return R(0) if v.lo <= 0 <= v.hi else min(abs(v.lo), abs(v.hi))


def sqrt_up(x):
    return R(1 + isqrt((x.numerator * GRID**2) // x.denominator), GRID)


def det(M):
    ans = box(0)
    for p in permutations(range(len(M))):
        inv = sum(u > v for i, u in enumerate(p) for v in p[i + 1 :])
        ans += (-1) ** inv * prod(row[j] for row, j in zip(M, p, strict=True))
    return ans


def replace(M, k, y):
    return [r[:k] + [t] + r[k + 1 :] for r, t in zip(M, y, strict=True)]


def up(n):
    return R(-((-GRID * n) // 1), GRID)


@lru_cache(maxsize=1)
def reference():
    return list_at(1, 9)


@dataclass(frozen=True)
class Affine:
    """Midpoint + nine signed linear terms + symmetric error.

    Each linear term multiplies an independent number in [-1,1]. The
    first eight refer to the ratios. The last refers to c=coth(A/2).
    """

    mid: R
    slopes: tuple = (R(0),) * 9
    err: R = R(0)

    def norm(self):
        return sum(map(abs, self.slopes)) + self.err

    def __add__(self, b):
        if not isinstance(b, Affine):
            return Affine(self.mid + b, self.slopes, self.err)
        return Affine(
            self.mid + b.mid,
            tuple(v + w for v, w in zip(self.slopes, b.slopes, strict=True)),
            self.err + b.err,
        )

    __radd__ = __add__

    def __mul__(self, b):
        if not isinstance(b, Affine):
            if b == 0:
                return Affine(R(0))
            return Affine(self.mid * b, tuple(v * b for v in self.slopes), self.err * abs(b))
        err = abs(self.mid) * b.err + abs(b.mid) * self.err + self.norm() * b.norm()
        return Affine(
            self.mid * b.mid,
            tuple(v * b.mid + self.mid * w for v, w in zip(self.slopes, b.slopes, strict=True)),
            up(err),
        )

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)


def dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), Affine(R(0)))


def mul(a, b):
    return [dot(a[: j + 1], b[j::-1]) for j in range(10)]


def transpose(M):
    return list(zip(*M, strict=True))


def columns(radius):
    c = R(25, 24)
    lo, hi = Q - radius, Q + radius
    root = Box(sqrt_up(lo) - R(1, GRID), sqrt_up(hi))
    sinh = outer((1 - box(Q, radius)) / (2 * root))

    def var(mid, width, i):
        return Affine(mid, tuple(width if i == j else R(0) for j in range(9)))

    obs = [var(v, radius, j) for j, v in enumerate(reference())]
    check(reference()[0] + radius < ((1 + root) / (2 * (1 - root))).lo, "exclude period two")
    cc = var(c, (1 + hi) / (1 - hi) - c, 8)
    lam = [Affine(R(0)), Affine(R(1))]
    for j, v in enumerate(obs, 2):
        lam.append((v if j == 2 or j % 2 else obs[0] * v) * R(1, factorial(j)))
    rhs = [(Affine(R(1)) if j % 2 else cc) * R(1, factorial(j)) for j in range(10)]
    powers = [[Affine(R(1))] + [Affine(R(0))] * 9, lam]
    for _ in range(2, 7):
        powers.append(mul(powers[-1], lam))
    return transpose(powers + [[-x for x in mul(col, rhs)] for col in powers[1:4]]), rhs, sinh


@lru_cache(maxsize=1)
def inverse():
    M, g, _ = columns(R(0))
    Y = sp.Matrix([[v.mid for v in row] for row in M]).inv()
    return [[R(x) for x in row] for row in Y.tolist()]


def reconstruct(radius):
    """Enclose the candidate Padé system after preconditioning.

    If M v = b, Z is the reference inverse and u the reference solution,
    then (I + A)(v-u) = pre with A=Z M-I and pre=Z(b-M u).
    Compute the row functional of v before handling the interval errors.
    """
    M, rhs, sinh = columns(radius)
    Z = inverse()
    u = [dot(row, [x.mid for x in rhs]).mid for row in Z]
    res = [g - dot(row, u) for row, g in zip(M, rhs, strict=True)]
    pre = [dot(row, res) for row in Z]
    A = [
        [dot(row, col) - int(i == j) for j, col in enumerate(transpose(M))]
        for i, row in enumerate(Z)
    ]
    check(all(t.mid == 0 for t in pre) and all(v.mid == 0 for row in A for v in row), "center")
    gamma = max(sum(v.norm() for v in row) for row in A)
    check(gamma < R(".006"), "matrix")
    bound = [max(v.norm() for v in pre) / (1 - gamma)] * 10
    for _ in range(3):
        bound = [
            up(pre[j].norm() + sum(v.norm() * b for v, b in zip(row, bound, strict=True)))
            for j, row in enumerate(A)
        ]

    def evaluate(w):
        mid = sum(x * y for x, y in zip(w, u, strict=True))
        shift = dot(w, pre)
        debt = sum(dot(w, col).norm() * b for col, b in zip(transpose(A), bound, strict=True))
        return outer(box(mid, shift.norm() + debt))

    def at(t, sign=0):
        def val(j, low, high):
            return [
                comb(k - low, j) * (t - 4) ** (k - low - j) / SCALE ** (k - low)
                if low + j <= k <= high and not (low == 6 and k == 6)
                else R(0)
                for k in range(10)
            ]

        B = [evaluate(val(i, 6, 9)) for i in range(4)]
        B[0] += 1
        P = []
        for j in range(7):
            a = val(j, 0, 6)
            b = val(j, 6, 9)
            P.append(
                evaluate([R(24, 7) * e - sign * g for e, g in zip(a, b, strict=True)])
                + (sinh - R(24, 7)) * evaluate(a)
                - sign * int(j == 0)
            )
        return P, B

    return at


@dataclass(frozen=True)
class Result:
    radius: R
    widths: tuple
    errors: tuple
    rouche: tuple
    pole: Box


RADIUS = R(1, 10**15)


def certify(radius=RADIUS):
    check(isinstance(radius, R) and radius > 0, "select a positive rational radius")
    return contacts(reconstruct(radius), radius, (".0071", ".2345", ".0643", ".0014"))


def contacts(at, radius, limits):
    """Common four-cluster test for either enclosure of the same rational pencil."""
    for a, b in (("-.35", "-.25"), ("-.05", ".05"), (".25", ".35")):
        check((at(R(a))[1][0] * at(R(b))[1][0]).hi < 0, "three pole intervals")
    roots = []
    values = []
    errors = []
    ratios = []
    widths = []
    for center, sign in ((-2, 1), (-R(1, 2), -1), (R(1, 2), 1), (2, -1)):
        t = R(center)
        h = {R(-2): R(".004"), R(-1, 2): R(".019"), R(1, 2): R(".006"), R(2): R(".001")}[t]
        widths.append(h)
        P, D = at(t, sign)
        lead = lower(P[2]) * h**2
        rest = sum(upper(a) * h**i for i, a in enumerate(P) if i != 2)
        check(lead > rest, "two zeros")
        ratios.append(rest / lead)
        denom = lower(D[0]) - sum(upper(D[j]) * h**j for j in range(1, 4))
        check(denom > 0, "pole-free cluster")
        eta = (rest + upper(P[2]) * h**2) / denom
        error = eta + sqrt_up(eta * (2 + eta))
        roots.append(box(t, h))
        values.append(box(-sign, error))
        errors.append(error)
    check(
        all(err < R(limit) for err, limit in zip(errors, limits, strict=True)),
        "local enclosures",
    )
    # A station with at most one pole would satisfy this four-row system
    # for the numerator coefficients and its pole. An affine station can
    # use any dummy pole, so a bounded pole interval rules it out.
    M = [[a**2, a, box(1), b] for a, b in zip(roots, values, strict=True)]
    rhs = [a * b for a, b in zip(roots, values, strict=True)]
    D = det(M)
    check(lower(D) > 0, "interpolation invertibility")
    pole = outer(det(replace(M, 3, rhs)) / D)
    check(upper(pole) < R(1, 4), "all stationary poles would be central")
    return Result(radius, tuple(widths), tuple(errors), tuple(ratios), pole)


if __name__ == "__main__":
    cert = certify()
    check(
        max(cert.rouche) < R(9, 10)
        and max(cert.errors) < R(47, 200)
        and upper(cert.pole) < R(4, 25),
        "published bounds",
    )
    print("Absolute errors at most", cert.radius, "in each ratio and Q")
    print("Largest remainder ratio", float(max(cert.rouche)))
    print("Largest response error", float(max(cert.errors)))
    print("Upper bound on absolute pole location", float(upper(cert.pole)))
