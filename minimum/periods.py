"""Find and certify the full interval of periods attaining a dual optimum.

Two outer supporting lines exclude every other period. Inside the proposed
interval, convexity on rationally verified rectangles supplies the upper
bounds. An inconclusive rectangle can always be split at an integer.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
from budget import Box, shape
from windows4 import moments
from dual import support, dual_total


@dataclass(frozen=True)
class Optima:
    total: int
    first: int
    last: int
    pieces: int

    @property
    def number(self):
        return self.last - self.first + 1


def rectangle(data, left, right):
    """Continuation of one separated solution over [left.n, right.n]."""
    if left.n >= right.n:
        return False
    u = Box(Q(1, right.n), Q(1, left.n))
    w = Box(min(left.w.lo, right.w.lo), max(left.w.hi, right.w.hi))
    _, a, T, V = shape(u, w, moments(data))
    ell = T - a
    return V.lo > 0 and ell.lo > 0 and ell.lo**2 > 27 * V.hi


def all_periods(data, *, max_supports=256):
    """Prove an interval of *all* optimal periods, or return None.

    The search proposes endpoints. The returned certificate uses separate
    proofs for the exterior and interior and requires R>=1 on the interval.
    The parameter max_supports limits cached support trials for this extra
    certificate. A failure does not invalidate the minimum from dual_total.
    """
    from counts import first_core, normalize

    d = normalize(data)
    n0 = first_core(d)
    answer = dual_total(d, n0)
    if answer is None:
        return None
    N, seed = answer
    rows = {v.n: v for v in seed}

    def row(n):
        if n not in rows:
            if max_supports and len(rows) >= max_supports:
                return None
            rows[n] = support(d, n)
        return rows.get(n)

    def ok(v):
        return v is not None and v.upper == v.lower == N and v.height2.lo >= 1 and v.gates <= v.n

    j = next((x.n for x in seed if ok(x)), None)
    if j is None:
        return None

    def endpoint(direction, limit):
        inside = j
        step = 1
        outside = None
        while inside != limit:
            trial = j + direction * min(step, abs(limit - j))
            if not ok(row(trial)):
                outside = trial
                break
            inside = trial
            step *= 2
        if outside is None:
            return inside
        while abs(outside - inside) > 1:
            mid = (inside + outside) // 2
            if ok(row(mid)):
                inside = mid
            else:
                outside = mid
        return inside

    first = endpoint(-1, n0)
    last = endpoint(1, N - 1)
    # Direct proof on each side. No inference from a failed search.
    if first > n0:
        left = row(first - 1)
        if not (left and left.side == -1 and left.lower > N):
            return None
    right = row(last + 1)
    if not (right and right.side == 1 and right.lower > N):
        return None

    stack = [(first, last)]
    pieces = 0
    while stack:
        i, k = stack.pop()
        a, b = row(i), row(k)
        if not ok(a) or not ok(b):
            return None
        if k - i <= 1 or rectangle(d, a, b):
            pieces += 1
            continue
        mid = (i + k) // 2
        stack.extend(((i, mid), (mid, k)))
    return Optima(N, first, last, pieces)


if __name__ == "__main__":
    for obs in (
        ("1/4", "1/100", "-3/20"),
        ("1/4", 0, "-9/50"),
        ("1/4", 0, "-299999997/1600000000"),
    ):
        print(obs, all_periods(obs))
