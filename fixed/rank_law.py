"""Finite certificates for the one-site Stieltjes rank law.

The variable x is a reciprocal eigenvalue. A positive root of Y ends
an interval and a positive root of X starts one. Exact reconstruction
uses the isolated algebraic roots. The midpoint replay is only a check.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import prod
import sympy as sp

from skellam import single
from drive import bias
from realize import check, rational, solve_pos, hankel, mul, series

x = sp.Symbol("x")


def poly(v):
    return sp.Poly(v, x, domain=sp.QQ)


def frac(v):
    return R(int(v.p), int(v.q))


@dataclass(frozen=True)
class Measure:
    rank: int
    origin: bool
    poles: object
    numerator: tuple


def represent(moments):
    """Return a minimum-node rule or None. No zero node is required.

    Use Gaussian quadrature with 2h available moments. In the one short
    case pin a node at zero and use the shifted orthogonal polynomial.
    """
    mu = tuple(map(rational, moments))
    L = len(mu)
    if L < 2 or mu[0] != 1:
        raise ValueError("Expected at least two moments, with total mass one")
    h = 0
    for i in range(1, (L + 1) // 2 + 1):
        try:
            solve_pos(hankel(mu, i), [R(0)] * i)
        except ValueError:
            break
        h = i
    shift = int(L == 2 * h - 1)
    k = h - shift
    try:
        a = solve_pos(hankel(mu, k, shift), [-v for v in mu[k + shift : 2 * k + shift]])
    except ValueError:
        return None
    F = poly(x**shift * (x**k + sum(c * x**j for j, c in enumerate(a))))
    zero = F.nth(0) == 0
    D = F.exquo(poly(x)) if zero else F
    k = D.degree()
    if D.nth(0) == 0 or not D.is_sqf or D.count_roots(0, sp.oo) != k:
        return None
    den = [(-1) ** j * frac(t) for j, t in enumerate(D.all_coeffs())]
    signed = [(-1) ** j * v for j, v in enumerate(mu)]
    W = tuple(mul(den, signed, h))
    if not W[-1] or series(W, den, L) != signed:
        return None
    return Measure(h, zero, D, W)


def minimum(q, data):
    """None means that this sufficient class of targets did not apply."""
    data = tuple(data)
    cert = represent(single(q, data))
    return len(data) + 3 - cert.rank if cert else None


def ordered(Y, X, bits):
    """List and color all root intervals, or reject the candidate."""
    J = Y * X
    if not J.is_sqf:
        return None
    events = []
    for p, name in ((Y, "Y"), (X, "X")):
        intervals = p.intervals(eps=sp.Rational(1, 2**bits))
        if len(intervals) != p.degree():
            return None
        for (a, b), mult in intervals:
            if a <= 0 or mult != 1:
                return None
            events.append((frac(a), frac(b), name))
    events.sort()
    on = [True, True]
    out = []
    last = R(0)
    for a, b, name in events:
        if a <= last or (name == "Y") not in on:
            return None
        site = on.index(name == "Y")
        out.append((a, b, name, site))
        on[site] = name == "X"
        last = b
    return tuple(out) if not any(on) else None


@dataclass(frozen=True)
class Certificate:
    ratios: tuple
    flux: tuple
    rule: Measure
    A: object
    B: object
    Y: object
    X: object
    residual: object
    epsilon: R
    events: tuple

    @property
    def size(self):
        return self.Y.degree()

    def midpoint(self):
        """Return a positive finite-rate approximation normalized to unit current."""
        C = (1 - self.flux[0]) * (1 - self.flux[1]) / (1 - prod(self.flux))
        roots = []
        stars = []
        for i in range(2):
            y = [(a + b) / 2 for a, b, e, k in self.events if k == i and e == "Y"]
            w = [(a + b) / 2 for a, b, e, k in self.events if k == i and e == "X"]
            roots.append(prod(y) / (C * prod(w)))
            for t in w:
                u = -t * prod(1 - j / t for j in y) / (C * prod(1 - j / t for j in w if j != t))
                stars.append((i, u, t))
        total = sum(roots) + sum(w for _, w, _ in stars)
        check(min(roots) > 0 and all(w > 0 for _, w, _ in stars), "interlaced residues")
        roots = [p / total for p in roots]
        edges = []
        for i, q in enumerate(self.flux):
            j = 1 - i
            edges.extend(
                [(i, j, 1 / ((1 - q) * roots[i]), i), (j, i, q / ((1 - q) * roots[j]), -i)]
            )
        for j, (i, u, t) in enumerate(stars, 2):
            edges.extend([(i, j, u / (total * t * roots[i]), 0), (j, i, 1 / t, 0)])
        return edges


def certify(q, data, bits=120):
    """Produce the polynomials for the optimal two-site graph.

    The output size is L+2-rank. Numerical approximations are unnecessary
    for deciding the signs, the multiplicities or the cost.
    """
    q = bias(q)
    data = tuple(map(rational, data))
    rule = represent(single(q, data))
    if not rule:
        raise ValueError("The single-site moment criterion is not satisfied")
    L = len(data) + 1
    h, D = rule.rank, rule.poles
    k = D.degree()
    p = 2 - int(rule.origin)
    q1 = (1 + q) / 2
    q2 = q / q1
    C = (1 - q1) * (1 - q2) / (1 - q)
    A = poly(
        D.as_expr() * x ** (h - k)
        - C * sum((-1) ** j * w * x ** (h - j - 1) for j, w in enumerate(rule.numerator))
    )
    check(A.is_sqf and A.count_roots(0, sp.oo) == h, "numerator roots")
    count = L - h - k
    check(count >= 0, "nonnegative padding")
    B = poly(1)
    if count:
        sep = 12
        while True:
            eps = sp.Rational(1, 2**sep)
            lo = D.intervals(eps=eps)[-1][0][1] if k else sp.Rational(0)
            hi = A.intervals(eps=eps)[-1][0][0]
            if hi > lo:
                break
            sep *= 2
        B = poly(prod(x - lo - j * (hi - lo) / (count + 1) for j in range(1, count + 1)))
    base = A * B * D
    F = A * poly(x**p)
    if k:
        inv = sp.invert(F, D)
    steps = 8
    while True:
        e = R(1, 2**steps)
        U = poly(base.nth(0) * (prod(x - j * e for j in range(1, p + 1)) - x**p))
        V = (-U * inv).rem(D) if k else poly(0)
        X = D * B + V
        Y = (F * X + U).exquo(D)
        check(Y.LC() == X.LC() == 1 and Y.degree() == L + 2 - h and X.degree() == L - h, "degrees")
        check(Y * D - F * X == U and U.degree() < p, "exact interpolation")
        if Y.nth(0) and X.nth(0):
            events = ordered(Y, X, max(bits, 4 * steps))
            if events:
                return Certificate(data, (q1, q2), rule, A, B, Y, X, U, e, events)
        steps *= 2
