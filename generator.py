"""Independent exact current checks using derivatives of a marked generator."""
from fractions import Fraction as Q
from math import comb


def solve(rows, rhs):
    """Pivoted elimination. Preserve sparse rows for long decorated cycles."""
    n = len(rows)
    a = [{i: Q(v) for i, v in enumerate(row) if v} for row in rows]
    b = list(map(Q, rhs))
    for j in range(n):
        k = next(i for i in range(j, n) if a[i].get(j))
        a[j], a[k] = a[k], a[j]
        b[j], b[k] = b[k], b[j]
        pivot = a[j].pop(j)
        a[j] = {i: x/pivot for i, x in a[j].items()}
        b[j] /= pivot
        for i in range(j+1, n):
            f = a[i].pop(j, None)
            if f:
                for idx, value in a[j].items():
                    a[i][idx] = a[i].get(idx, 0)-f*value
                b[i] -= f*b[j]
    for j in reversed(range(n)):
        b[j] -= sum(v*b[k] for k, v in a[j].items())
    return b


def transitions(forward, reverse, side=()):
    """A clockwise ring and an optional linear path at site 0."""
    n = len(forward)
    for i, (u, w) in enumerate(zip(forward, reverse)):
        j = (i+1) % n
        mark = int(j == 0)
        yield i, j, u, mark
        yield j, i, w, -mark
    i = 0
    for j, (u, w) in enumerate(side, n):
        yield i, j, u, 0
        yield j, i, w, 0
        i = j


def count(n, directed_edges, order=4):
    """Each edge is (start, end, positive rate, signed increment).

    Tilt the off-diagonal entries. Normalize the final eigenvector component
    to one near zero. Differentiating the right eigenproblem gives a single
    bordered matrix with one right-hand side for each successive order.
    """
    edges = tuple(directed_edges)
    a = [[Q(0)]*n for _ in range(n)]
    for i, j, rate, mark in edges:
        if not 0 <= i < n or not 0 <= j < n or rate < 0:
            raise ValueError("Invalid directed edge")
        a[i][i] -= rate
        a[i][j] += rate
    matrix = [row[:-1]+[-1] for row in a]
    eigenvectors, cumulants = [[Q(1)]*n], [Q(0)]
    marked = [(i, j, rate, mark) for i, j, rate, mark in edges if mark]
    for r in range(1, order+1):
        rhs = [Q(0)]*n
        for h in range(1, r+1):
            prev = eigenvectors[r-h]
            c = comb(r, h)
            for i, j, rate, mark in marked:
                rhs[i] -= c*rate*mark**h*prev[j]
            if h < r:
                for i in range(n):
                    rhs[i] += c*cumulants[h]*prev[i]
        sol = solve(matrix, rhs)
        eigenvectors.append(sol[:-1]+[Q(0)])
        cumulants.append(sol[-1])
    return tuple(cumulants[1:])
