"""Two positive-rate generators with the same marked stationary record.

The observed channel is 0 -> 1 and its reverse. Both models become
reversible on removing it. The first has one independent cycle and seven
states. The second has two independent cycles and six states. Decorating
each state scales these counts by d without changing either cycle rank.
"""

from fractions import Fraction as R
import sympy as sp

from invisible import SCALE, check_index, plan, list_at
from cycle import target
from generator import count
from realize import check

z = sp.Symbol("z")


def seven():
    return [
        (i, j, v, int((i, j) == (0, 1)) - int((i, j) == (1, 0))) for i, j, v, _ in plan().edges()
    ]


def six():
    """All rates are rational after diagonal similarity.

    Use the vector (133,37) at the terminals. For a hidden column with
    entries sqrt(g)*a and sqrt(g)*b compute its terminal contributions
    without ever rounding the square root.
    """
    a, rho, b, w2 = R(2, 3), R(55, 269), R(549171, 378214), R(538, 703)
    vec = (133, 37)
    out = [
        (0, 1, 7 * vec[1] / (SCALE * a * vec[0]), 1),
        (1, 0, vec[0] / (7 * SCALE * a * vec[1]), -1),
    ]

    def column(k, g, coeff, scale):
        t = scale * sum(x * y for x, y in zip(coeff, vec, strict=True))
        for i, u in enumerate(coeff):
            if u:
                out.extend(
                    (
                        (i, k, g * u * t / (SCALE * a * vec[i]), 0),
                        (k, i, u * vec[i] / (SCALE * t), 0),
                    )
                )

    column(2, a + rho, (R(1), rho / (a + rho)), R(1, 4))
    column(3, a + rho - rho**2 / (a + rho), (R(0), R(1)), R(1, 4))
    column(4, b, (R(1), R(1)), 4 / (16 - w2))
    out.extend(((4, 5, w2 / (4 * SCALE), 0), (5, 4, 4 / SCALE, 0)))
    return out


def decorate(d, base):
    """Apply the same deterministic rational substitution at all vertices."""
    check_index(d)
    edges = base()
    n = 1 + max(max(i, j) for i, j, _, _ in edges)
    out = [(i, j, d * v, b) for i, j, v, b in edges]
    for i in range(n):
        for h in range(1, d):
            j = n * h + i
            out.extend(((i, j, R(100 * h), 0), (j, i, R(100 * h), 0)))
    return n * d, out


def matrices(n, edges):
    S = sp.zeros(n)
    J = [sp.zeros(n) for _ in range(2)]
    for i, j, r, mark in edges:
        check(r > 0 and i != j and mark in (-1, 0, 1), "edge")
        S[i, i] -= r
        if mark:
            J[int(mark < 0)][i, j] += r
        else:
            S[i, j] += r
    return S, J[0], J[1]


def kernel(n, edges):
    """Exact terminal resolvent and stationary terminal weights."""
    S, F, B = matrices(n, edges)
    Q = S + F + B
    check(all(sum(Q.row(j)) == 0 for j in range(n)), "rows")
    # A detailed balance check on every unmarked edge, by propagation.
    m = {0: sp.Integer(1)}
    todo = [0]
    while todo:
        i = todo.pop()
        for j in range(n):
            if i == j or not S[i, j]:
                continue
            check(S[j, i] > 0, "reversible edge")
            weight = m[i] * S[i, j] / S[j, i]
            if j in m:
                check(weight == m[j], "cycle without the marked edge")
            else:
                m[j] = weight
                todo.append(j)
    check(len(m) == n and m[0] * F[0, 1] == 49 * m[1] * B[1, 0], "only affinity")
    A = Q.T
    A[-1, :] = sp.ones(1, n)
    rhs = sp.zeros(n, 1)
    rhs[-1, 0] = 1
    pi = A.inv() * rhs
    check(min(pi) > 0 and pi[0] * F[0, 1] - pi[1] * B[1, 0] == 1, "mean current")
    # Work with the two requested columns of the full matrix inverse.
    M = z * sp.eye(n) - S
    q = M.inv(method="DM")[:2, :2].applyfunc(sp.cancel)
    return (F[0, 1], B[1, 0]), tuple(pi[:2]), q


def verify(d, full=True):
    """Compare stationary laws as rational functions, including waiting times."""
    n, e = decorate(d, seven)
    m, h = decorate(d, six)
    check(n == 7 * d and m == 6 * d and len(e) == 2 * n and len(h) == 2 * (m + 1), "topology")
    t, p, X = kernel(n, e)
    u, v, Y = kernel(m, h)
    check(t == u and p == v, "marked rates and stationary weights")
    check(all(sp.cancel(a) == 0 for a in X - Y), "entire terminal resolvent")
    if full:
        for size, edges in ((n, e), (m, h)):
            L = 13 * d - 4
            check(count(size, edges, L) == target(list_at(d, L)), "marked derivatives")
    return t, p, X


if __name__ == "__main__":
    for multiplier in (1, 2):
        t, p, X = verify(multiplier)
        print("States", 7 * multiplier, 6 * multiplier)
        print("Common marked rates", t, "and stationary terminal probabilities", p)
    print("Six-state example. Source, target, rate, mark")
    for edge in six():
        print(*edge)
