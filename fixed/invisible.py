"""Exact rational examples where a winding current forces canceled modes.

At Q=1/49 the reduced discriminant has degrees (6d,6d-3), whereas
the least number of states is 7d. The matrices below use two identical
ring-site responses and a third distinct one, each on a single path.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import prod
import sympy as sp

from drive import R, observations
from realize import check, path_rates, series, transfer
from generator import count

Q = R(1, 49)
C = R(25, 24)
SCALE = R(889056, 1306859)
z = sp.Symbol("z")


def U(t):
    return R(2, 3) * (t - 1 / t)


def V(t):
    return 2 * t * (703 * t * t - 538) / (2329 * t * t - 220)


def curve(t):
    return (2812 * t**6 - 28077 * t**4 + 27252 * t * t - 3472) / (9 * t * (2329 * t * t - 220))


def check_index(d):
    if not isinstance(d, int) or d < 1:
        raise ValueError("d must be a positive integer")


@lru_cache(maxsize=64)
def lift(d):
    check_index(d)
    return sp.cancel(4 + SCALE / d * (z + sum(100 * i * z / (z + 100 * i) for i in range(1, d))))


def coefficients(p):
    return [R(int(c.p), int(c.q)) for c in sp.Poly(p, z, domain=sp.QQ).all_coeffs()[::-1]]


def fraction(f):
    return tuple(coefficients(p) for p in sp.cancel(f).as_numer_denom())


@lru_cache(maxsize=64)
def response(d, fun):
    """Convert the rational diagonal to positive path rates."""
    W = lift(d)
    g = sp.cancel(fun(W))
    top, bot = fraction(g)
    slope = top[-1] / bot[-1]
    at0 = top[0] / bot[0]
    num, den = fraction((g - at0) / (slope * z) - 1)
    path = path_rates(num, den)
    a, b = transfer(path)
    check(len(a) == len(path) and all(min(pair) > 0 for pair in path), "positive paths")
    return slope, path


@dataclass(frozen=True)
class Triangle:
    d: int
    slopes: tuple
    paths: tuple

    @property
    def size(self):
        return 3 + sum(map(len, self.paths))

    def edges(self):
        # Positive null vector of the zero-frequency, untilted pencil.
        vec = (38, 74, 147)
        factors = (1, 1, 7)
        nxt = 3
        for i, (m, path) in enumerate(zip(self.slopes, self.paths, strict=True)):
            j = (i + 1) % 3
            h = factors[i]
            yield i, j, h * vec[j] / (m * vec[i]), int(i == 2)
            yield j, i, vec[i] / (self.slopes[j] * h * vec[j]), -int(i == 2)
            prev = i
            for a, b in path:
                yield prev, nxt, a, 0
                yield nxt, prev, b, 0
                prev = nxt
                nxt += 1


def plan(d=1):
    s, p = response(d, U)
    t, r = response(d, V)
    model = Triangle(d, (s, s, t), (p, p, r))
    check(tuple(map(len, model.paths)) == (2 * d - 1, 2 * d - 1, 3 * d - 1), "path sizes")
    return model


def list_at(d, L=None):
    """Exact target ratios via the prescribed rational discriminant."""
    check_index(d)
    if L is None:
        L = 13 * d - 4
    if not isinstance(L, int) or L < 2:
        raise ValueError("Need L>=2")
    num, den = fraction((R(7, 24) * curve(lift(d)) - C) / z)
    signed = series(num, den, L)
    return observations(1, C, [a * (-1) ** j for j, a in enumerate(signed)])


def replay(d, L=None):
    """Independent generator recurrence at any requested order."""
    if L is None:
        L = 13 * d - 4
    model = plan(d)
    n = model.size
    return count(n, [(n - 1 - i, n - 1 - j, v, k) for i, j, v, k in model.edges()], L)


def marked_determinant(d, full=True):
    """Use the actual row generator, with all tree vertices retained."""
    model = plan(d)
    n = model.size
    a = sp.zeros(n)
    for i, j, v, _ in model.edges():
        a[i, i] += v
        a[i, j] -= v
    b = a + z * sp.eye(n)
    F = b[3:, 3:].det(method="domain-ge")
    P = b.det(method="domain-ge")
    fw = prod(-a[i, (i + 1) % 3] for i in range(3))
    bw = prod(-a[(i + 1) % 3, i] for i in range(3))
    check(fw == 49 * bw, "affinity")
    D = sp.Poly(F, z, domain=sp.QQ)
    G = sp.Poly(P, z, domain=sp.QQ)
    check(G.nth(1) == (fw - bw) * D.nth(0), "unit mean")
    H = sp.Poly(P + (fw + bw) * F, z, domain=sp.QQ)
    g = sp.gcd(H, D)
    if full:
        actual = (P / F / (fw - bw) + C) * R(24, 7)
        check(sp.cancel(actual - curve(lift(d))) == 0, "rational discriminant")
    return H, D, g


if __name__ == "__main__":
    from cycle import target

    for index in (1, 2):
        model = plan(index)
        H, D, g = marked_determinant(index)
        check(g.degree() == index and H.degree() == model.size == 7 * index, "canceled factors")
        L = 13 * index - 4
        check(target(list_at(index, L)) == replay(index, L), "full generator cumulants")
        print(
            "d",
            index,
            "states",
            model.size,
            "observations",
            L,
            "reduced degrees",
            H.degree() - g.degree(),
            D.degree() - g.degree(),
        )
    print("Seven-state example. Source, target, exact rate, mark")
    for edge in plan().edges():
        print(*edge)
