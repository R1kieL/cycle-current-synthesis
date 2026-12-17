"""Estimate a current cumulant from signed events, with the lower ones given.

One unit of time means C1=1. A passage ends when the signed total first
reaches the next higher integer. Discard the first passage. The experimental
input is a sequence of (event time, sign) with exact times, in increasing order.
Use rational strings or integers for a reproducible numerical replay.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import factorial, comb

import drive
from cycle import ratios
from generator import solve, count
from realize import check, rational


def moments(cumulants):
    """Raw positive first-passage moments using the inverse counting series."""
    c = tuple(map(rational, cumulants))
    if not c or c[0] != 1:
        raise ValueError("Supply current cumulants starting with mean one")
    if len(c) == 1:
        return (R(1),)
    b = drive.jet(ratios(c))
    ks = [(-1) ** (j + 1) * factorial(j) * x for j, x in enumerate(b)]
    v = [R(1)]
    for j in range(1, len(c) + 1):
        v.append(sum(comb(j - 1, i - 1) * ks[i] * v[j - i] for i in range(1, j + 1)))
    return tuple(v[1:])


def offset(lower):
    """E[W^L] = offset(lower) + (-1)^L C_L."""
    c = tuple(map(rational, lower))
    if not c or c[0] != 1:
        raise ValueError("Supply the known lower cumulants starting with one")
    if len(c) == 1:
        return R(1)
    return moments((*c, R(0)))[-1]


@dataclass(frozen=True)
class Estimate:
    value: R
    used: int
    required: int
    complete: bool


def estimate(events, duration, lower, interval):
    """Clipped raw-moment estimate using a deterministic number of passages.

    interval bounds the unknown *ordinary* C_L. A short record uses its
    midpoint. The flag is part of the output. No ex post choice of sample
    count or deletion of long waits is made.
    """
    lower = tuple(map(rational, lower))
    L = len(lower) + 1
    base = offset(lower)
    a, b = map(rational, interval)
    H = rational(duration)
    if not (a < b and H > 0):
        raise ValueError("Supply an increasing interval and positive duration")
    n = H // 8
    prev = None
    now = R(0)
    total = record = 0
    used = 0
    accum = R(0)
    for t, j in events:
        t = rational(t)
        if not now < t <= H or j not in (-1, 1):
            raise ValueError("Times must increase in (0,duration], signs are +/-1")
        now = t
        total += j
        if total > record:
            record = total
            if prev is not None and used < n:
                accum += (t - prev) ** L
                used += 1
            prev = t
    if not n or used < n:
        return Estimate((a + b) / 2, used, n, False)
    value = (-1) ** L * (accum / n - base)
    return Estimate(max(a, min(b, value)), used, n, True)


def lifted(graph, L):
    """Independent first-passage computation on two copies of the graph.

    Mark the forward wrap onto vertex 0 and its reverse. Absorb at positions
    plus or minus one full turn, then restart on a negative exit. Calculations
    use the finite killed generator, with no inverse counting series.
    """
    n, edges = graph
    edges = tuple(edges)
    layers = [(i, j) for i in (-1, 0) for j in range(n) if (i, j) != (-1, 0)]
    pos = {x: h for h, x in enumerate(layers)}
    N = len(layers)
    M = [[R(0)] * N for _ in range(N)]
    r = {sign: [R(0)] * N for sign in (-1, 1)}
    for row, (a, b) in enumerate(layers):
        for i, j, v, t in edges:
            if b != i:
                continue
            dest = (a + t, j)
            M[row][row] += v
            if dest in pos:
                M[row][pos[dest]] -= v
            else:
                check(dest in ((-1, 0), (1, 0)), "marked wrap")
                r[dest[0]][row] += v
    exit_series = {}
    for sign in (-1, 1):
        rhs = r[sign]
        coeff = []
        for _ in range(L + 1):
            value = solve(M, rhs)
            coeff.append(value[pos[(0, 0)]])
            rhs = [-v for v in value]
        exit_series[sign] = coeff
    lo, hi = exit_series[-1], exit_series[1]
    check(hi[0] + lo[0] == 1 and hi[0] > lo[0], "positive drift")
    # F = hi + lo F^2. Terms containing the current coefficient are moved left.
    f = [R(1)]
    for j in range(1, L + 1):
        s = hi[j]
        for a in range(j + 1):
            s += lo[a] * sum(
                f[i] * f[j - a - i] for i in range(j - a + 1) if max(i, j - a - i) < j
            )
        f.append(s / (1 - 2 * lo[0]))
    return tuple(factorial(j) * (-1) ** j * f[j] for j in range(1, L + 1))


def audit(extended=False):
    import sampling
    import kinetics
    import ladder
    from skellam import FluxPlan

    examples = list(sampling.examples(10**9).values())[: 4 if extended else 2]
    examples.append(kinetics.seven()[0])
    examples.append(kinetics.under_cap("11/100", 2, 3000))
    path = FluxPlan(
        (R(1, 2), R(1, 3), R(1, 7)),
        (R(1, 5), R(1, 5), R(3, 5)),
        ((R(1, 7), ((R(2), R(1)), (R(2), R(1)))), (R(1), ()), (R(1), ())),
    )
    examples.append((path.size, tuple(path.edges())))
    L = 8 if extended else 5
    for graph in examples:
        c = count(*graph, L)
        v = lifted(graph, L)
        check(moments(c) == v, "stopped recurrence and tilted generator")
        for j in range(2, L + 1):
            check(offset(c[: j - 1]) + (-1) ** j * c[j - 1] == v[j - 1], "known prefix offset")
    third = (1, *ladder.data()[:2])
    check(offset(third) == R(285, 2) and moments(third)[-1] == R(99, 4), "fourth statistic")
    t = [(1, 1), (2, -1), (3, 1), (5, 1), (8, 1), (9, 1)]
    ans = estimate(t, 16, third, (-200, 200))
    check(ans == Estimate(26, 2, 2, True), "distinct records and fixed count")
    check(estimate(t[:4], 16, third, (-100, 200)) == Estimate(50, 1, 2, False), "censored end")
    check(estimate(t, 16, third, (0, 20)).value == 20, "clipping")
    check(estimate(t[:4], 7, third, (0, 20)) == Estimate(10, 0, 0, False), "short duration")
    check(estimate(t[:5], 8, third, (0, 200)).complete, "one passage at the endpoint")
    for bad in [[(1, 1), (1, -1)], [(1, 2)], [(17, 1)], [(0, 1)]]:
        try:
            estimate(bad, 16, third, (0, 20))
        except ValueError:
            continue
        raise AssertionError("Invalid record accepted")
    print(len(examples), "independent first-passage recurrences through order", L)


if __name__ == "__main__":
    audit(True)
