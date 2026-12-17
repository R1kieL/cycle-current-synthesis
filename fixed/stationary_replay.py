"""Second stationary-point exclusion using an unexpanded constrained dual.

No import from the research modules. The exclusion uses only the standard
library and rounds every enclosure outwards to a 60-bit fractional grid.
See REVIEW.md for notation, derivations and the symmetric control point.
"""

from collections import Counter
from math import isqrt, prod
from fractions import Fraction as F


S = 1 << 60


class D:
    """Closed interval [lo/S,hi/S]. Denominators must be strictly positive."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return D(-self.hi, -self.lo)

    def __add__(self, v):
        if isinstance(v, int):
            return D(self.lo + S * v, self.hi + S * v)
        return D(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        return self + -v

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if isinstance(v, int):
            if v >= 0:
                return D(self.lo * v, self.hi * v)
            return D(self.hi * v, self.lo * v)
        items = (self.lo * v.lo, self.lo * v.hi, self.hi * v.lo, self.hi * v.hi)
        return D(min(items) // S, -((-max(items)) // S))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if isinstance(v, int):
            if v <= 0:
                raise ValueError("positive denominator required")
            return D(self.lo // v, -((-self.hi) // v))
        return self * (1 / v)

    def __rtruediv__(self, v):
        if self.lo <= 0:
            raise ValueError("denominator crosses zero")
        return D(S * S // self.hi, -((-S * S) // self.lo)) * v

    def sqrt(self):
        return D(isqrt(self.lo * S), 1 + isqrt(self.hi * S))

    def mid(self):
        a = (self.lo + self.hi) // 2
        return D(a, a)

    def meet(self, b):
        a = D(max(self.lo, b.lo), min(self.hi, b.hi))
        if a.lo > a.hi:
            raise Empty
        return a

    def half(self):
        w = self.mid().lo
        if not self.lo < w < self.hi:
            raise ValueError("grid exhausted")
        return (D(self.lo, w), D(w, self.hi))

    def __repr__(self):
        return f"[{self.lo / S:.6f},{self.hi / S:.6f}]"


class Empty(Exception):
    pass


def box(l, r=None):
    if r is None:
        r = l
    return D(F(l) * S // 1, -((-F(r) * S) // 1))


h = box("1/11000")
Q = box("1/9")
unit = box(0, 1)
jk = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
ref = box("7/8")
target = box("3/4")


def geometry(q):
    flux = [v / (1 - v) for v in q]
    c = [1 + flux[j] + flux[k] for i, j, k in jk]
    C = [(1 - q[i]) * (1 - q[j] * q[k]) / (1 - Q) for i, j, k in jk]
    C = [
        u.meet((1 - v) * (1 - Q / v) / (1 - Q)).meet(box(0, "1/2"))
        for u, v in zip(C, q, strict=True)
    ]
    a = prod(1 - v for v in q) / (1 - Q)
    return C, c, a


def X(z):
    return (z - 3 * h + ((z + h) * (z + 9 * h)).sqrt()) / 4


def values(p, l, geom):
    C, c, _ = geom
    Y = [p[j] * C[k] + p[k] * C[j] for i, j, k in jk]
    # Vary v and its Legendre transform with the exact positive root.
    x = [X(l + y) for y in Y]
    v = [t - h + h * h / (t + h) for t in x]
    H = [t * t - 2 * h * t + 4 * h * h - 8 * h * h * h / (t + 2 * h) for t in x]
    # d=z-2v. Use 0 <= d <= h in the secant estimate.
    d = [h - 2 * h * h * h / ((t + h) * (t + 2 * h)) for t in x]
    loss = [p[i] * d[i] / 2 + h * c[i] * v[i] for i in range(3)]
    return Y, v, H, loss


def narrow(p, l, geom):
    """Intersect with the multiplier and two projected mass equations."""
    C, c, a = geom
    Y, _, _, b = values(p, l, geom)
    l = l.meet(2 * (ref + sum(b)))
    V = []
    W = []
    for i, k in [(0, 2), (2, 0)]:
        # dp_i - dp_1 = 0. Eliminate p_1, which belongs to the middle edge.
        div = C[k] * C[k] - a * a * p[k]
        if div.lo <= 0:
            return p, l
        diff = C[1] - C[i]
        diff = diff.meet(a * (c[1] - c[i]))
        Ydiff = (Y[i] - Y[1]).meet(C[k] * (p[1] - p[i]) + diff * p[k])
        corr = 2 * D(0, h.hi) * Ydiff + 4 * (C[k] * (b[1] - b[i]) + diff * b[k])
        W.append(1 - corr / div)
        V.append(1 - diff * (C[i] + C[1]) / div)
    den = 4 - V[0] * V[1]
    if den.lo <= 0:
        return p, l
    p0 = p[0].meet((2 * W[0] - V[0] * W[1]) / den)
    p2 = p[2].meet((2 * W[1] - V[1] * W[0]) / den)
    p1 = p[1].meet((den - (2 - V[1]) * W[0] - (2 - V[0]) * W[1]) / den).meet(1 - p0 - p2)
    return [p0, p1, p2], l


def dual(q, p, l, geom):
    """Dual value and gradients in p, log q and the multiplier l."""

    C, c, a = geom
    Y, v, H, _ = values(p, l, geom)
    P = [p[i] - h * c[i] for i in range(3)]
    M = [P[i] * v[i] for i in range(3)]
    N = ref + sum(C[i] * p[j] * p[k] for i, j, k in jk)
    B = l * N + a * prod(p) - sum(z * hh for z, hh in zip(P, H, strict=True))
    dp = []
    dq = []
    for i, j, k in jk:
        dp.append(l * Y[i] + a * p[j] * p[k] - H[i] - C[k] * M[j] - C[j] * M[k])
        dc = q[i] / ((1 - q[i]) * (1 - q[i]))
        dC = (q[j] * q[k] - q[i]) / (1 - Q)
        vpart = p[j] * p[k] * (l - v[j] - v[k]) + h * (p[k] * c[j] * v[j] + p[j] * c[k] * v[k])
        dq.append(dC * vpart - a * prod(p) * q[i] / (1 - q[i]) + h * dc * (H[j] + H[k]))
    return B, dp, dq, N - sum(M)


def rectangle(left, right, goal=target):
    try:
        mid = (Q / (left * right)).meet(D(left.lo, right.hi))
    except Empty:
        return "order"
    q = (left, mid, right)
    geom = geometry(q)
    if sum(geom[1]).lo > 14 * S:
        return "flux"
    p = [unit] * 3
    l = box("1.75", "1.76")
    try:
        for _ in range(5):
            p, l = narrow(p, l, geom)
    except Empty:
        return "constraint"
    B, dp, dq, _ = dual(q, p, l, geom)
    if max(t.lo for t in dq) > min(t.hi for t in dq):
        return "q"
    if max(t.lo for t in dp) > min(t.hi for t in dp):
        return "p"
    if B.hi < goal.lo or B.lo > goal.hi:
        return "value"
    a, b = left.mid(), right.mid()
    q0 = (a, Q / (a * b), b)
    p0 = (p[0].mid(), 1 - p[0].mid() - p[2].mid(), p[2].mid())

    # The center uses the exact dependent coordinates. They need not be
    # ordered or inside a contracted interval. Include the entire segment.
    def hull(ar, pt):
        return (ar[0], D(min(ar[1].lo, pt[1].lo), max(ar[1].hi, pt[1].hi)), ar[2])

    qwide = hull(q, q0)
    pwide = hull(p, p0)
    if qwide[1].lo <= Q.hi or qwide[1].hi >= S:
        return None
    _, dp, dq, dl = dual(qwide, pwide, l, geometry(qwide))
    l0 = l.mid()
    center = dual(q0, p0, l0, geometry(q0))[0]
    # Delta log(q_i) = Delta q_i / xi_i for xi_i in the original interval.
    total = dl * (l - l0)
    for i in (0, 2):
        total += (dq[i] - dq[1]) * (q[i] - q0[i]) / q[i] + (dp[i] - dp[1]) * (p[i] - p0[i])
    w = center + total
    if w.lo > goal.hi or w.hi < goal.lo:
        return "center"
    return None


def control():
    """A known stationary value must survive when used in place of 3/4."""
    # By permutation symmetry the equal-flux, equal-mass point is critical.
    # Construct its value from the physical constraints, independently of dual().
    d = 10**15
    lo, hi = 0, d
    while hi - lo > 1:
        k = (lo + hi) // 2
        if 9 * k**3 <= d**3:
            lo = k
        else:
            hi = k
    q = box(F(lo, d), F(hi, d))
    c = (1 + q) / (1 - q)
    a = (1 - q) * (1 - q) * (1 - q) / (1 - Q)
    C = c * a
    m = (ref + C / 3) / 3
    v = m / (box("1/3") - h * c)
    x = (v + (v * v + 4 * h * v).sqrt()) / 2
    b = 3 * m * (x - 2 * C / 3) + a / 27
    side = box(".4807", ".4808")
    if not side.lo <= q.lo <= q.hi <= side.hi or rectangle(side, side, b) is not None:
        raise ArithmeticError("a known stationary point was excluded")
    if b.lo <= target.hi and target.lo <= b.hi:
        raise ArithmeticError("symmetric point was not separated")


def certify():
    control()
    stack = [(box(".14", ".49"), box(".47", ".85"), 0)]
    data = Counter()
    mx = 0
    while stack:
        x, y, d = stack.pop()
        mx = max(mx, d)
        reason = rectangle(x, y)
        if reason:
            data[reason] += 1
        else:
            if d >= 16:
                raise ArithmeticError(f"unresolved rectangle {x!r}, {y!r}")
            stack.extend((u, v, d + 1) for u in x.half() for v in y.half())
    expected = {"q": 46173, "center": 899, "order": 728, "constraint": 169, "flux": 89}
    if data != expected or mx != 11:
        raise ArithmeticError(f"subdivision changed {data}, depth {mx}")
    print("Unexpanded dual", dict(data), sum(data.values()), "rectangles, depth", mx)


def identities():
    """Optional SymPy cross-check. Invoked by verify.py only."""
    import sympy as sp
    from itertools import permutations

    x, e = sp.symbols("x e", positive=True)
    v = x * x / (x + e)
    z = sp.cancel(sp.diff(v * x, x) / sp.diff(v, x))
    if not (sp.factor(z - (2 * x - e * x / (x + 2 * e))) == 0):
        raise ArithmeticError("slope identity")
    if not (sp.factor(x**3 / (x + 2 * e) - (v * z - x * v)) == 0):
        raise ArithmeticError("slope identity")
    if not (sp.factor(2 * x * x + (3 * e - z) * x - 2 * e * z) == 0):
        raise ArithmeticError("slope identity")
    if not (sp.factor(z - 2 * v - e * x * (x + 3 * e) / ((x + e) * (x + 2 * e))) == 0):
        raise ArithmeticError("slope identity")
    print("Explicit positive root, Legendre slope and secant enclosures agree")
    p0, p1 = sp.symbols("p0 p1")
    p = p0, p1, 1 - p0 - p1
    A, C1, C2, C3, L, R = sp.symbols("A C1 C2 C3 L R")
    C = C1, C2, C3
    loss = sp.symbols("l0:3")
    I = range(3)
    others = lambda i: tuple(j for j in I if i != j)
    c = lambda i, j: C[3 - i - j] if i != j else 0
    Y = [sum(c(i, j) * p[j] for j in I) for i in I]
    u = [(L + Y[i]) * p[i] / 2 - loss[i] for i in I]
    for i, j, k in permutations(I):
        d = Y[i] - Y[j]
        # H_i-H_j divided by Y_i-Y_j integrates v= (lambda+Y - correction)/2.
        delta_H = d * ((2 * L + Y[i] + Y[j]) / 4 - R / 2)
        true = (
            L * d + A * p[k] * (p[j] - p[i]) - delta_H - sum((c(i, h) - c(j, h)) * u[h] for h in I)
        )
        red = (
            (C[k] ** 2 - A**2 * p[k]) * (p[i] - p[j])
            + (C[i] ** 2 - C[j] ** 2) * p[k]
            + 2 * R * d
            + 4 * sum((c(i, h) - c(j, h)) * loss[h] for h in I)
        )
        relation = A**2 - 4 * A + sum(C) ** 2 - 2 * sum(y**2 for y in C)
        if not (sp.rem(sp.expand(4 * true - red), relation, A) == 0):
            raise ArithmeticError("projection identity")
    print("All six projected exact derivative identities including secants and contraction signs")
    q0, q2 = sp.symbols("q0 q2", positive=True)
    Q = sp.Rational(1, 9)
    q = q0, Q / q0 / q2, q2
    s = tuple(t / (1 - t) for t in q)
    C = tuple((1 - t) * (1 - Q / t) / (1 - Q) for t in q)
    a = prod(1 - t for t in q) / (1 - Q)
    b = tuple(1 + sum(s[j] for j in others(i)) for i in I)
    H = sp.symbols("H0:3")
    M = sp.symbols("M0:3")
    # Differentiate the physical stationary Lagrangian independently with
    # H_i treated at first order. Check two normalized log-coordinate derivatives.
    J = L * (sp.Rational(7, 8) + sum(C[i] * prod(p[j] for j in others(i)) for i in I)) + a * prod(
        p
    )
    Y = [sum(c(i, j) * p[j] for j in I) for i in I]

    def raw(index):
        i = index
        j, k = others(i)
        return (
            (Q / q[i] - q[i]) / (1 - Q) * (L * p[j] * p[k] - p[j] * M[k] - p[k] * M[j])
            - a * prod(p) * s[i]
            + e * q[i] / (1 - q[i]) ** 2 * (H[j] + H[k])
        )

    for j in (0, 2):
        value = q[j] * (
            J.diff(q[j]) + sum(e * H[i] * b[i].diff(q[j]) - M[i] * Y[i].diff(q[j]) for i in I)
        )
        if not (sp.cancel(sp.together(value - raw(j) + raw(1))) == 0):
            raise ArithmeticError("projection identity")
    print("Two independent log-ratio derivatives of the raw constrained Lagrangian")


if __name__ == "__main__":
    certify()
