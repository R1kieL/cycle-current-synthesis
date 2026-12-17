"""Recover a rational discriminant and apply the one-attachment inverse.

All tests use rational polynomial arithmetic. If the number of observations
is insufficient for uniqueness, or a multi-site inverse is still needed,
the routine returns None. No numerical spectrum determines a decision.
"""

from dataclasses import dataclass
import sympy as sp

from drive import bias
from skellam import single

z = sp.Symbol("z")


def poly(f):
    return sp.Poly(f, z, domain=sp.QQ)


def recover(n, off, q, data):
    """Numerator H and denominator R for c + G_1, reduced and R(0)=1.

    Require L >= n+2*off. A failure under that hypothesis rules out
    every graph of the given period and hidden-state budget.
    """
    q = bias(q)
    data = tuple(data)
    L = len(data) + 1
    if n < 2 or off < 0 or L < n + 2 * off:
        raise ValueError("Need n >= 2, r >= 0 and L >= n + 2r")
    c = (1 + q) / (1 - q)
    jet = [c] + [(-1) ** i * a for i, a in enumerate(single(q, data))]
    truncated = poly(sum(a * z**i for i, a in enumerate(jet)))
    if off:
        mat = sp.Matrix(
            [
                [jet[i - j] for j in range(1, off + 1)] + [-jet[i]]
                for i in range(n + off + 1, L + 1)
            ]
        )
        rows, pivots = mat.rref()
        if off in pivots:
            return None
        # All solutions have the same reduced rational function.
        R = poly(1 + sum(rows[i, off] * z ** (j + 1) for i, j in enumerate(pivots)))
    else:
        R = poly(1)
    raw = truncated * R
    if any(raw.nth(i) for i in range(n + off + 1, L + 1)):
        return None
    H = poly(sum(raw.nth(i) * z**i for i in range(n + off + 1)))
    g = sp.gcd(H, R)
    H, R = H.exquo(g), R.exquo(g)
    u = R.nth(0)
    H, R = H.mul_ground(1 / u), R.mul_ground(1 / u)
    if H.degree() != n + R.degree() or H.LC() <= 0 or R.LC() <= 0:
        return None
    return H, R


@dataclass(frozen=True)
class Test:
    possible: bool
    separated: bool
    extra: int
    period: int
    word: str

    def decision(self, one_gate=False):
        if not self.possible:
            return False
        if one_gate:
            return self.separated
        if self.separated or self.period == 2:
            return True
        return None


def spectrum(H, R):
    """Merge the middle zeros, poles and two endpoint levels.

    H is the numerator of c+G_1, not the unshifted generator determinant.
    A letter y is a zero of H. A letter x is a pole. A letter e is a
    band edge. Repetitions encode multiplicities.
    """
    c = H.nth(0)
    n = H.degree() - R.degree()
    if (
        n < 2
        or R.nth(0) != 1
        or c <= 1
        or H.nth(1) - c * R.nth(1) != 1
        or sp.gcd(H, R).degree() != 0
    ):
        raise ValueError("Need a reduced normalized discriminant")
    E = H**2 - R**2 * (c * c - 1)
    word = ""
    for (_a, b), labels in sp.intervals([H, R, E]):
        if len(labels) != 1 or b > 0:
            return Test(False, False, R.degree(), n, word)
        i, m = next(iter(labels.items()))
        word += "yxe"[i] * m
    rejected = Test(False, False, R.degree(), n, word)
    if H.LC() <= 0 or R.LC() <= 0 or not H.is_sqf or word.count("y") != H.degree():
        return rejected
    if word.count("x") != R.degree() or word.count("e") != E.degree():
        return rejected
    # The height starts at n, and must stay between 0 and n.
    a = n
    for ch in word:
        a += (ch == "x") - (ch == "y")
        if not 0 <= a <= n:
            return rejected
    # Each middle zero has two band edges. At a closed gap the same
    # repeated endpoint contributes twice.
    bands = word.split("y")
    if bands[0] != "e" or bands[-1] != "e":
        return rejected
    if any(not (g.startswith("e") and g.endswith("e") and g.count("e") == 2) for g in bands[1:-1]):
        return rejected
    return Test(True, all(g.count("x") <= 1 for g in bands), R.degree(), n, word)


def decide(n, off, q, data, one_gate=False):
    data = tuple(data)
    if len(data) + 1 < n + 2 * off:
        return None
    row = recover(n, off, q, data)
    if row is None:
        return False
    return spectrum(*row).decision(one_gate)
