"""Two-terminal inverse when the alternative path has length two.

The marked channel connects terminals 0 and 1. Input rows (t,u,c,v)
encode the real symmetric residue [[u,c],[c,v]] at -t of the hidden
return matrix after balancing the terminals. Both competition classes
use the entire stationary record, including the signs and times.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as R
import sympy as sp

from drive import rational
from realize import path_rates, check


@dataclass(frozen=True)
class Counts:
    general: int
    ring: int
    ratio: R
    low: R
    high: R

    @property
    def saving(self):
        return self.ring - self.general


def parse(rows):
    data = tuple(tuple(map(rational, row)) for row in rows)
    seen = set()
    for t, u, c, v in data:
        if t <= 0 or t in seen or min(u, c, v) < 0 or u + v <= 0 or u * v < c * c:
            raise ValueError(
                "Use distinct positive pole magnitudes and nonzero nonnegative PSD residues"
            )
        seen.add(t)
    if not any(c > 0 for _, _, c, _ in data):
        raise ValueError("No connection between terminals")
    return data


def count(rows):
    """Exact state counts for compatible rational balanced residues."""
    data = parse(rows)
    shared = [(u, c, v) for _, u, c, v in data if c > 0]
    low = max(c / v for u, c, v in shared)
    high = min(u / c for u, c, v in shared)
    if low > high:
        raise ValueError("No triangle orientation fits all shared poles")
    general = 2 + sum(1 + int(u * v > c * c) for _, u, c, v in data)

    def score(tau):
        return 2 + sum(int(c > 0) + int(u > tau * c) + int(tau * v > c) for _, u, c, v in data)

    best, ratio = min((score(t), t) for t in (low, high))
    return Counts(general, best, ratio, low, high)


def groups(rows, triangle):
    """Map each common nonnegative direction to its positive scalar poles."""
    data = parse(rows)
    ratio = count(data).ratio if triangle else None
    table = defaultdict(list)
    for t, u, c, v in data:
        if c:
            tau = ratio if ratio is not None else u / c
            table[tau, R(1)].append((t, c / tau))
            u -= c * tau
            v -= c / tau
        if u:
            table[R(1), R(0)].append((t, u))
        if v:
            table[R(0), R(1)].append((t, v))
    return dict(table)


def branch(poles):
    """A single contact with a positive path replacing collinear columns."""
    z = sp.Symbol("z")
    N = sum(w for _, w in poles)
    C = sum(w / t for t, w in poles)
    if len(poles) == 1:
        return N, C, ()
    resolvent = sum(w / (z + t) for t, w in poles) / N
    remainder = sp.cancel((1 / resolvent - N / C) / z - 1)

    def coeff(p):
        return [R(u) for u in sp.Poly(p, z, domain=sp.QQ).all_coeffs()[::-1]]

    a, b = remainder.as_numer_denom()
    side = path_rates(coeff(a), coeff(b))
    check(len(side) + 1 == len(poles), "minimal branch degree")
    return N, C, side


def build(rows, triangle, marked=(2, 1), balance=(1, 1)):
    """A rational physical realization with the minimum for the selected class.

    The positive diagonal balance vector symmetrizes the silent return matrix.
    """
    m, n = map(rational, marked)
    l = tuple(map(rational, balance))
    if len(l) != 2 or min(m, n, *l) <= 0:
        raise ValueError("Positive marked rates and two positive balancing entries required")
    data = parse(rows)
    out = [(0, 1, m, 1), (1, 0, n, -1)]
    nxt = 2
    for vec, poles in groups(data, triangle).items():
        N, C, side = branch(poles)
        total = sum(v * a for v, a in zip(vec, l, strict=True))
        for i, v in enumerate(vec):
            if v:
                out.extend(
                    ((i, nxt, C * total * v / l[i], 0), (nxt, i, N * l[i] * v / (C * total), 0))
                )
        for a, b in side:
            out.extend(((nxt, nxt + 1, a, 0), (nxt + 1, nxt, b, 0)))
            nxt += 1
        nxt += 1
    sizes = count(data)
    check(nxt == (sizes.ring if triangle else sizes.general), "branch count")
    return nxt, out


def sharp(size):
    """Exact data maximizing the triangle cost at a given general minimum."""
    if not isinstance(size, int) or size < 3:
        raise ValueError("Need at least three states")
    k = (size - 3) // 2
    rows = [(1, 1, 1, 1)] + [(j, 2, 1, 2) for j in range(2, k + 2)]
    if size % 2 == 0:
        rows.append((k + 2, 1, 0, 0))
    return parse(rows)


def extract(n, edges):
    """Exact silent Schur complement for terminals 0,1 in an explicit graph."""
    from records import matrices

    S, F, B = matrices(n, edges)
    z = sp.Symbol("z")
    M = (z * sp.eye(n - 2) - S[2:, 2:]).inv(method="DM")
    Z = (S[:2, 2:] * M * S[2:, :2]).applyfunc(sp.cancel)
    return (F[0, 1], B[1, 0]), S[:2, :2], Z


if __name__ == "__main__":
    for v in range(3, 12):
        rows = sharp(v)
        ans = count(rows)
        big = build(rows, True)
        small = build(rows, False)
        check(extract(*big) == extract(*small), "terminal matrix")
        check(ans.saving == (v - 3) // 2, "sharp bound")
        print("Minimum", v, "triangle minimum", ans.ring, "additional states", ans.saving)
