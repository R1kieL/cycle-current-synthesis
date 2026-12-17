"""A shifted Skellam reference and its strong, matching and weak drives.

The decision formulas are exact for rational Q. The optional weak-drive
even-order witness brackets an algebraic network by rational data. Always
use a direct count to quantify the rounding error in that example.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import prod

from drive import bias, inverse_moments, rational_radical, small_plan, works
from cycle import strict, split_moments, positive
from realize import check, series, hankel
from two import poisson, cost


@dataclass(frozen=True)
class FluxPlan:
    """Stationary flux ratios, site masses and normalized quadrature rules."""

    q: tuple
    p: tuple
    rules: tuple

    @property
    def size(self):
        return len(self.p) + sum(len(side) for _, side in self.rules)

    def edges(self):
        n = len(self.p)
        check(len(self.q) == len(self.rules) == n and n >= 2, "dimensions")
        root = [p * rule[0] for p, rule in zip(self.p, self.rules, strict=True)]
        check(sum(self.p) == 1 and min(root) > 0, "site probabilities")
        nxt = n
        for i, (q, (_, side)) in enumerate(zip(self.q, self.rules, strict=True)):
            check(0 < q < 1, "edge flux ratio")
            j = (i + 1) % n
            yield i, j, 1 / ((1 - q) * root[i]), int(j == 0)
            yield j, i, q / ((1 - q) * root[j]), -int(j == 0)
            prev = i
            for a, b in side:
                yield prev, nxt, a, 0
                yield nxt, prev, b, 0
                prev = nxt
                nxt += 1


def single(q, data):
    q = bias(q)
    return inverse_moments(1, (1 + q) / (1 - q), data)


def single_plan(q, data):
    """An optimal two-site plan for any strictly positive single-site jet."""
    q = bias(q)
    mu = single(q, data)
    if not strict(mu):
        raise ValueError("Both one-site moment blocks must be positive definite")
    q1 = (1 + q) / 2
    q2 = q / q1
    C = (1 - q1) * (1 - q2) / (1 - q)
    eps = R(1, 2)
    while True:
        numerator = [R(1)] + [(-1) ** j * v / (1 - eps) for j, v in enumerate(mu[1:], 1)]
        m = tuple((-1) ** j * y for j, y in enumerate(series(numerator, [R(1), C * eps], len(mu))))
        if strict(m):
            first = split_moments(m)
            return FluxPlan((q1, q2), (1 - eps, eps), (first, (R(1), ())))
        eps /= 2


def minimum(q_ref, q, L, shift=0):
    """Exact on the strong side, at the match, and where two sites work.

    None on the weak side means that the shortest feasible ring exceeds two
    sites or no ring is feasible. It is not a proof of global impossibility.
    """
    q_ref, q = bias(q_ref), bias(q)
    data = poisson(q_ref, L, shift)
    if L == 2:
        return cost(q, data)
    if q < q_ref:
        return L // 2 + 2
    if q == q_ref:
        return L + 1
    if works(2, q, data):
        return 2 * ((L + 1) // 2)
    return None


def combined(mu, C):
    """Moments of J satisfying J+C*J**2/4=G, from G/z moments."""
    seq = []
    for j, v in enumerate(mu):
        seq.append(v + C * sum(seq[i] * seq[j - 1 - i] for i in range(j)) / 4)
    return tuple(seq)


def weak_interval(q_ref, q, L, shift=0, bits=144):
    """Bracket a semidefinite shifted block starting from a strict two-site fit.

    Zero is never used as a lower feasible endpoint. If an endpoint is
    itself singular the routine requires a different input or exact rule.
    """
    q_ref, q = bias(q_ref), bias(q)
    if not q > q_ref or L < 4 or L % 2 or bits < 16:
        raise ValueError("Use a weaker drive and even L >= 4, with at least 16 bits")
    u = rational_radical(q, 2)
    if not u:
        raise ValueError("This witness uses rational sqrt(Q)")
    data = poisson(q_ref, L, shift)
    mu = single(q, data)
    lo, hi = R(0), (1 - u) / (1 + u)

    def good(x):
        return positive(hankel(combined(mu, x), L // 2, 1))

    if good(lo) or not good(hi):
        raise ValueError("Use a strictly feasible weak-drive example")
    for _ in range(bits):
        mid = (lo + hi) / 2
        if good(mid):
            hi = mid
        else:
            lo = mid
    check(not good(lo) and good(hi), "shifted block bracket")
    return lo, hi


def weak_plan(q_ref, q, L, shift=0, bits=144):
    """Approximate the even-order weak-drive witness, preserving exact Q.

    C is approached on its positive-definite side. The lower L-1 cumulants
    are exact, while the last is independently checked against the target.
    The error can be reduced by increasing bits.
    """
    q = bias(q)
    _, bound = weak_interval(q_ref, q, L, shift, bits)
    u = rational_radical(q, 2)
    lo, hi = u, R(1)

    def C(t):
        return (1 - t) * (1 - q / t) / (1 - q)

    for _ in range(bits + 10):
        mid = (lo + hi) / 2
        if C(mid) >= bound:
            lo = mid
        else:
            hi = mid
    q1 = lo
    data = poisson(q_ref, L, shift)
    mu = combined(single(q, data), C(q1))
    rule = split_moments(mu[:-1])
    return FluxPlan((q1, q / q1), (R(1, 2),) * 2, (rule, rule))


def witness(q_ref, q, L, shift=0, bits=144):
    """The weak even case is rounded. The remaining plans are exact.

    For the matching and odd weak plans this helper uses rational sqrt(Q).
    """
    q_ref, q = bias(q_ref), bias(q)
    if L < 3:
        raise ValueError("Use L >= 3 for this family of optimal plans")
    data = poisson(q_ref, L, shift)
    if q < q_ref:
        return single_plan(q, data)
    if q > q_ref and L % 2 == 0 and L >= 4:
        return weak_plan(q_ref, q, L, shift, bits)
    u = rational_radical(q, 2)
    if not u:
        raise ValueError("Use rational sqrt(Q) to return rational rates")
    return small_plan(2, (1 + u) / (2 * (1 - u)), data)


def direct(plan, L):
    from generator import count

    edges = list(plan.edges())
    check(min(v for _, _, v, _ in edges) > 0, "positive rates")
    n = plan.size
    return count(n, [(n - 1 - i, n - 1 - j, v, k) for i, j, v, k in edges], L)


def ring_bias(plan):
    if isinstance(plan, FluxPlan):
        return prod(plan.q)
    return ((plan.n * plan.f - 1) / (plan.n * plan.f + 1)) ** plan.n


if __name__ == "__main__":
    from cycle import target

    q0 = R(1, 9)
    for order in range(3, 9):
        values = []
        obs = target(poisson(q0, order))
        for q in (R(1, 16), q0, (R(1, 3) + R(1, 10**10)) ** 2):
            plan = witness(q0, q, order)
            check(ring_bias(plan) == q and plan.size == minimum(q0, q, order), "cost and bias")
            errors = [abs(x - y) for x, y in zip(direct(plan, order), obs, strict=True)]
            check(not any(errors[:-1]) and errors[-1] < R(1, 10**34), "generator")
            values.append(plan.size)
        print("Order", order, "stronger, matched, weaker", *values)
