"""Dimension bound and removal of a forced plain terminal in a longer cycle.

Rows and columns follow readout.py. The linear dimension is a lower bound
on every Markov realization, including ones with several driven cycles.
The upper bound assumes compatibility with a single-cycle graph.
"""

from dataclasses import dataclass
import sympy as sp
from ports import build, sharp
from readout import sample, sizes, recover, z, p, infinity
from realize import check, rational


@dataclass(frozen=True)
class Dimensions:
    period: int
    linear: int
    cap: int
    plain_left: bool
    plain_right: bool


def rates(K):
    return [infinity(z * K[i, i]) for i in (0, 1)]


def dimensions(K):
    """Require simple real poles as in a reversible silent graph."""
    Z = recover(K)
    if Z[0, 1] == 0 or Z[1, 0] == 0:
        raise ValueError("A silent return path between terminals is required")
    a, b = map(p, Z[0, 1].as_numer_denom())
    n = 2 + b.degree() - a.degree()
    D = p(1)
    for v in Z:
        D = sp.lcm(D, p(v.as_numer_denom()[1])).monic()
    if not D.is_sqf or not D.nth(0) or D.count_roots(-sp.oo, 0) != D.degree():
        raise ValueError("Silent graph fails the simple negative pole test")
    U, V, W, T = (p(sp.cancel(v * D.as_expr())) for v in Z)
    rank_two = D.degree() - sp.gcd(D, U * T - V * W).degree()
    M = 2 + D.degree() + rank_two
    check(M >= n >= 3, "relative degree")
    # Every adjacent pair of sites can carry at most M-n local poles.
    # The two endpoints together can use at most M-2.
    cap = n + min(((n + 1) // 2) * (M - n), (n * (M - n) + n - 2) // 2)
    left = rank_two == 0 and sp.gcd(D, T).degree() == 0
    right = rank_two == 0 and sp.gcd(D, U).degree() == 0
    return Dimensions(n, M, cap, left, right)


def remove(K, private=0):
    """Shorten the chain after assigning a private return term to the left.

    This function performs the algebraic substitution. For a nonzero
    assignment the caller must establish positivity, pole availability
    and compatibility of the remaining problem as described in the paper.
    """
    Z = recover(K)
    P = sp.cancel(private)
    m, n = rates(K)
    M = (sp.diag(m, n) * K.inv()).applyfunc(sp.cancel)
    a = infinity(M[0, 0] - z) - m - P.subs(z, 0)
    R = sp.cancel(Z[0, 0] - P)
    if a <= 0 or R == 0:
        raise ValueError("The connecting edge is missing")
    b = infinity(z * R) / a
    if b <= 0:
        raise ValueError("The connecting reverse rate is missing")
    N = sp.Matrix(
        [[a * b / R, b * M[0, 1] / R], [a * M[1, 0] / R, M[1, 1] + M[1, 0] * M[0, 1] / R]]
    )
    return (N.inv() * sp.diag(b, n)).applyfunc(sp.cancel)


def peel(K):
    """Exact forced reductions followed by the length-three test.

    Return the two bounds and a single-cycle optimum, or None as the last
    value if neither boundary is forced before reaching a triangle.
    """
    start = dimensions(K)
    extra = 0
    while True:
        shape = dimensions(K)
        check(shape.period + extra == start.period, "period recursion")
        if shape.period == 3:
            end = sizes(K)
            check(end.general + extra == start.linear, "observable dimension")
            return start, end.ring + extra
        if not shape.plain_left:
            if not shape.plain_right:
                return start, None
            K = K[::-1, ::-1]
        K = remove(K)
        extra += 1


def extend(graph, rate=2):
    """Insert a plain source of the marked channel. The affinity is unchanged."""
    n, edges = graph
    h = rational(rate)
    if h <= 0:
        raise ValueError("Use a positive new rate")
    out = []
    for i, j, r, mark in edges:
        if mark == 1:
            check((i, j) == (0, 1), "marked channel")
            out.extend(((n, 0, r, 0), (0, n, h, 0), (0, 1, h, 1)))
        elif mark == -1:
            out.append((1, 0, r, -1))
        else:
            out.append((i if i else n, j if j else n, r, 0))
    return n + 1, out


def pair(n, base, mark=2):
    if n < 3:
        raise ValueError("Use n>=3")
    rows = sharp(base)
    big = build(rows, True, marked=(mark, 1))
    small = build(rows, False, marked=(mark, 1))
    for j in range(n - 3):
        big = extend(big, 3 + j)
        small = extend(small, 3 + j)
    return small, big


if __name__ == "__main__":
    for n in (3, 4, 5, 6):
        small, big = pair(n, 7)
        K = sample(*small)
        check(K == sample(*big), "extension equality")
        shape, size = peel(K)
        check(
            shape.period == n and shape.linear == small[0] and size == big[0], "forced extension"
        )
        print(shape, "minimum single cycle", size)
