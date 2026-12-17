"""Sharp lower bounds on distinct attachment sites, with realizing leaf designs.

Family indexed by the integer M >= 25:
    F=1/4, S=0, K=-3(1-1/M)/16.  The affinity is free.
n=None denotes a free core length. All inclusion decisions are rational.
Brackets that do not separate an integer fail explicitly.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

from realize import check, rational


@dataclass(frozen=True)
class Box:
    lo: Q
    hi: Q

    def __post_init__(self):
        check(self.lo <= self.hi and isinstance(self.lo, Q) and isinstance(self.hi, Q), "rational box")

    def __add__(self, x):
        x = interval(x)
        return Box(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        x = interval(x)
        v = [p*q for p in (self.lo, self.hi) for q in (x.lo, x.hi)]
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = interval(x)
        check(x.lo*x.hi > 0, "division across zero")
        return self*Box(1/x.hi, 1/x.lo)

    def __rtruediv__(self, x):
        return interval(x)/self

    def __pow__(self, k):
        check(isinstance(k, int) and k >= 0, "positive integer power")
        a, b = self.lo**k, self.hi**k
        if k > 0 and k % 2 == 0 and self.lo*self.hi <= 0:
            return Box(Q(0), max(a, b))
        return Box(min(a, b), max(a, b))

    def middle(self):
        return (self.lo+self.hi)/2


def interval(x, radius=0):
    if isinstance(x, Box):
        return x
    x, radius = rational(x), rational(radius)
    return Box(x-radius, x+radius)


def data(M):
    if not isinstance(M, int) or M < 25:
        raise ValueError("This certificate uses M >= 25, an integer")
    return Q(1, 8), Q(1, 32), Q(1, 128)+Q(1, 512*M)


def shape(u, w, obs):
    m1, m2, m3 = obs
    a = u*w
    t = (2*m1-w*a)/(2*(1-w))
    v = (m2-w*a*a/3)/(1-w)-t*t
    diff = w*a**3/4+3*t*(m2-w*a*a/3)-2*(1-w)*t**3-m3
    return diff, a, t, v


def root(M, n, bits=110):
    obs = data(M)
    if n is not None and (not isinstance(n, int) or n < 4*M+3):
        raise ValueError("The core length must be at least 4*M+3")
    u = Q(0) if n is None else Q(1, n)
    l, h = Q(494, 1000), Q(52, 100)
    check(shape(u, l, obs)[0] > 0 > shape(u, h, obs)[0], "weight bracket")
    for _ in range(bits):
        x = (l+h)/2
        if shape(u, x, obs)[0] > 0:
            l = x
        else:
            h = x
    return u, Box(l, h)


def floor_sqrt(x):
    check(x >= 0, "negative square root")
    return isqrt(x.numerator//x.denominator)


def gates(M, n, bits=110):
    """Return the minimum count of distinct attachment sites and a box for R^2."""
    u, w = root(M, n, bits)
    _, a, t, v = shape(u, w, data(M))
    check(t.lo-a.hi > 0 and 0 < 27*v.lo <= 27*v.hi < (t.lo-a.hi)**2, "separated bands")
    square = (1-w)**2/(12*v)
    lower = floor_sqrt(square.lo)
    check(lower**2 < square.lo <= square.hi < (lower+1)**2, "increase bits or test exact equality")
    check(n is None or lower < n, "not enough sites")
    return lower+1, square


def optimum(M=25):
    """Return the smallest total number of states and all optimal pairs (n,g)."""
    data(M)
    n = 4*M+3
    best, pairs = 2*n, []
    while n <= best:
        g = gates(M, n)[0]
        if n+g < best:
            best, pairs = n+g, []
        if n+g == best:
            pairs.append((n, g))
        n += 1
    return best, pairs


def leaf_template(M=25, n=111, digits=28, reverse_ratio="1e-18"):
    """Rational approximation to a minimal leaf construction.

    The exact positive-rate existence proof uses continuity. This function
    rounds the one-way inverse before turning on positive reverse rates.
    It does not claim to return exact target data.
    """
    eps = rational(reverse_ratio)
    if n is None or not 0 < eps < 1 or not isinstance(digits, int) or digits < 10:
        raise ValueError("Use a finite core, 0 < reverse_ratio < 1 and digits >= 10")
    g = gates(M, n)[0]
    u, box = root(M, n, 4*digits+10)
    w = Q(round(box.middle()*10**digits), 10**digits)
    _, a, t, v = shape(u, w, data(M))
    width = (1-w)/g
    nside = g//2
    x2 = (v-width**2/12)*Q(g, 2*nside)
    shift = Q(floor_sqrt(x2*10**(2*digits)), 10**digits)
    centers = [t-shift]*nside+[t+shift]*nside+[t]*(g-2*nside)
    edges = []
    for i in range(n):
        if i < g:
            b, c = centers[i]-width/2, centers[i]+width/2
            check(0 < a < b < c, "leaf parameters")
            u = b/(a*c)
            attach = (b-a)*(c-b)/(a*b*c)
            edges.extend([(i, n+i, attach, 0), (n+i, i, 1/b, 0)])
        else:
            u = 1/a
        edges.append((i, (i+1) % n, u, int(i == n-1)))
        edges.append((i, (i-1) % n, u*eps, -int(i == 0)))
    return n+g, [(i, j, rate/(1-eps), mark) for i, j, rate, mark in edges]


def perturbation(n, g):
    """Certify a continuous inverse on a small data cube before adding reverse rates."""
    M = 25
    u, w = root(M, n)
    rad = Q(1, 10**11)
    obs = [interval(m, rad) for m in data(M)]
    w = interval(w.middle(), Q(1, 10**8))
    check(shape(u, w.lo, obs)[0].lo > 0 > shape(u, w.hi, obs)[0].hi, "cube bracket")
    _, a, t, v = shape(u, w, obs)
    check((t-a).lo > 0 and (3*v-(t-a)**2).hi < 0, "cube derivative")
    width = (1-w)/g
    x2 = (v-width**2/12)*Q(g, 2*(g//2))
    check(0 < x2.lo and x2.hi < Q(1, 400), "cube split")
    check(a.hi < t.lo-Q(1, 20)-width.hi/2 and t.hi+Q(1, 20)+width.hi/2 < Q(1, 2),
          "positive rates throughout cube")
    check(n <= 2000 and 400*n*Q(1, 10**18) < rad, "perturbed series margin")


def verify():
    # Uniform rational estimates in the proof for all M >= 25.
    w0, w1, u1 = Q(".494"), Q(".52"), Q(".01")
    x = 1/(1-w0)
    c = (Q(1, 4)-u1*w1*w1)/2
    check(c*x-u1*w1 > Q(".239") and 2*c*c*x > Q(1, 32), "center")
    check(x/32-(c*x)**2 < Q(".00205") < Q(".239")**2/27, "variance")
    check((1-w1)**2 > 9*12*Q(".00205"), "three sites")
    check(shape(Q(0), w0, data(25))[0] > 0, "left sign")
    check(shape(u1, w1, (Q(1, 8), Q(1, 32), Q(1, 128)))[0] < 0, "right sign")
    first = [gates(25, n)[0] for n in range(103, 116)]
    check(first == [70, 44, 35, 30, 27, 25, 23, 21, 20, 19, 19, 18, 17], "gate table")
    check(gates(25, None)[0] == gates(25, 2000)[0] == 6, "free gate count")
    best, pairs = optimum()
    check(best == 131 and pairs == [(110, 21), (111, 20), (112, 19)], "total budget")
    for n, g in [(103, 70), *pairs, (2000, 6)]:
        perturbation(n, g)
    print("Minimum total and optimal (ring, leaf) pairs:", best, pairs)
    print("Five positive reverse-rate existence boxes and all smaller budgets passed.")


if __name__ == "__main__":
    verify()
    for n in range(103, 132):
        g, q = gates(25, n)
        print(f"n={n:3d}  R~{float(q.middle())**.5:9.6f}  gates={g:2d}  total={n+g:3d}")
