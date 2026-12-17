"""Closed decisions when a two-site ring is possible at the prescribed affinity.

The only irrational operations needed by the classification are real
radicals. Z3 evaluates them as algebraic numbers. No optimization solver
or root tolerances are used here.
"""

from fractions import Fraction as R
import z3 as z
from drive import bias, observations
from realize import rational, check


def truth(t):
    if isinstance(t, bool):
        return t
    v = z.simplify(t)
    if not (z.is_true(v) or z.is_false(v)):
        raise ArithmeticError("An algebraic sign did not simplify")
    return z.is_true(v)


def root(v):
    if isinstance(v, (R, int)):
        v = z.RealVal(v)
    return z.simplify(z.Sqrt(v))


def ell(q):
    """tanh(A/4), where q=exp(-A)."""
    u = root(bias(q))
    return z.simplify((1 - u) / (1 + u))


def coefficients(q, data):
    """G_1(B) = z + a*z**2 + b*z**3 + d*z**4. Return the specified prefix."""
    q = bias(q)
    obs = tuple(map(rational, data))
    if not 1 <= len(obs) <= 3 or obs[0] <= 0:
        raise ValueError("Use (F,), (F,S) or (F,S,K) with F positive")
    c = (1 + q) / (1 - q)
    f = obs[0]
    a = (c - f) / 2
    if len(obs) == 1:
        return (a,)
    s = obs[1]
    b = (1 - s - 6 * f * a) / 6
    if len(obs) == 2:
        return a, b
    d = (c - f * obs[2] - (8 * s + 6 * f * f) * a - 36 * f * b) / 24
    return a, b, d


def data_from(q, a, b, d):
    """Ratios with prescribed G_1 coefficients."""
    q = bias(q)
    a, b, d = map(rational, (a, b, d))
    return observations(1, (1 + q) / (1 - q), (1, -a, b, -d))


def two_gates(a, b, L):
    """A two-attachment lower bound applying to every competing period."""
    if a <= 0:
        return b <= a * a
    return truth(b <= -a * (L - 2 * root(a * L)))


def bare_three(q, a, b, d):
    """The two extreme cubics of a bare three-site period."""
    if d or a <= 0 or b <= 0:
        return False
    q = bias(q)
    c = (1 + q) / (1 - q)
    s = -4 * a**3 + 18 * a * b
    mid = a * a - 4 * b + s * c - 27 * b * b * (2 * c * c - 1)
    radius = s - 54 * b * b * c
    return mid >= 0 and mid * mid >= radius * radius * (c * c - 1)


def one_leaf(a, b, d, L):
    """Check a three-state model after bare two-state fits have been handled."""
    if not b:
        return False
    x = -d / b
    if x <= 0 or b + a * x <= 0:
        return False
    disc = x * x - x * L + L * L - 3 * a * L
    if truth(disc <= 0):
        return False
    sign = 1 if b > 0 else -1
    y = z.simplify((x + L - sign * root(disc)) / 3)
    if not (truth(y > 0) and truth(y < L) and truth(sign * (x - y) > 0)):
        return False
    return truth(sign * ((x - y) * (y * (1 - y / L) - a) - b) >= 0)


def height(a, b, d):
    return -d + 3 * a * b - 2 * a**3


def symmetric(a, r, t):
    """Centered height along the equal-leaf curve."""
    v = t * t - r
    return -2 * t**3 + a * v + v * v / (t - a)


def cost(q, data):
    """The minimum over ALL periods, or None if two ring sites cannot fit.

    For L=2 or 3 this also handles every input whose shortest period is two.
    """
    q = bias(q)
    row = coefficients(q, data)
    a = row[0]
    L = ell(q)
    t = z.simplify(L / 4)
    if truth(a > t):
        return None
    if a > 0 and not any(row[1:]):
        return 2
    if truth(t == a):
        return None
    if len(row) == 1:
        return 3
    b = row[1]
    r = a * a - b
    if truth(r >= t * t):
        return None
    forced = two_gates(a, b, L)
    if len(row) == 2:
        return 4 if forced else 3
    d = row[2]
    val = height(a, b, d)
    if truth(val < symmetric(a, r, t)):
        return None
    if forced:
        check(r >= 0, "forced-attachment sign")
        return 4 if val < 0 and val * val > 4 * r**3 else 5
    if bare_three(q, a, b, d) or one_leaf(a, b, d, L):
        return 3
    return 4


def poisson(q, order, shift=0):
    """Target G_1(B)=z/(1+shift*z) through order L."""
    q = bias(q)
    t = rational(shift)
    if t < 0 or not isinstance(order, int) or order < 2:
        raise ValueError("Use a nonnegative shift and an integer order >= 2")
    return observations(1, (1 + q) / (1 - q), [t**j for j in range(order)])


def renewal_match(q, data):
    """Return the all-order L+1 certificate when the shifted target matches."""
    q = bias(q)
    data = tuple(map(rational, data))
    if not data:
        raise ValueError("Missing F")
    t = (data[0] - (1 + q) / (1 - q)) / 2
    if t >= 0 and data == poisson(q, len(data) + 1, t):
        return len(data) + 2
    return None


if __name__ == "__main__":
    ref = (R(5, 4), 1, 1)
    for Q in (R(1, 10), R(1, 9) - R(1, 10**70), R(1, 9), R(1, 9) + R(1, 10**70), R(14, 125)):
        print("Q =", Q, "minimum", cost(Q, ref))
