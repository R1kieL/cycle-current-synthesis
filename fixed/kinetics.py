"""Sharp rate bounds at a fixed period and on the drive staircase.

Use Q=exp(-A). Escape rates are total rates of leaving a state in
the time unit C1=1. They include every channel and tree jump.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from math import lcm, prod

from drive import bias, root_interval, from_f, inverse_moments
from cycle import atom, split_moments, strict, target
from realize import check, hankel, rational, solve_pos, transfer, series
from budget import Box, interval as box
import ladder
from rational_plan import common
from generator import count


@dataclass(frozen=True)
class RootBounds:
    zero_mass: R
    inverse_moment: R
    forward: R
    ring_escape: R
    attained: bool
    states: int


def root_bounds(n, f, data):
    """General ring-site bounds for rational f=coth(A/2n)/n.

    The two infima are for the maximum forward ring rate and maximum
    *ring-site* escape rate. Other vertices can impose further limits.
    """
    f = rational(f)
    from_f(n, f)
    mu = inverse_moments(n, f, data)
    split_moments(mu)
    strict_even = len(mu) % 2 == 0 and strict(mu)
    delta = atom(mu)
    sub = mu[:-1] if strict_even else mu
    if len(sub) == 1:
        d, side = R(1), ()
    else:
        d, side = split_moments(sub)
    check(d == delta, "extreme root mass")
    J = d * side[0][0] if side else R(0)
    k = len(side)
    if k:
        b = [1 - d, *mu[1:k]]
        v = solve_pos(hankel(mu, k, 1), b)
        check(J == sum(x * y for x, y in zip(b, v, strict=True)), "inverse moment")
        check(transfer(side)[1][-1] != 0, "path degree")
    fwd = n * (n * f + 1) / (2 * d)
    rate = (n * n * f + J) / d
    return RootBounds(d, J, fwd, rate, not strict_even, n * (1 + k) + int(strict_even))


def pair_plan(n, f, data, forward, escape):
    """Test a geometric forward rate and a mean ring escape rate exactly.

    For rational f and rational target values return identical rational
    paths with both rates constant on the ring. Raise ValueError when
    the pair is outside the envelope. Off-ring exits are uncontrolled.
    """
    from drive import Plan
    from realize import quadrature, path_rates

    f, forward, escape = map(rational, (f, forward, escape))
    from_f(n, f)
    if forward <= 0 or escape <= 0:
        raise ValueError("Positive rates required")
    delta = n * (n * f + 1) / (2 * forward)
    J = delta * escape - n * n * f
    if not 0 < delta <= 1 or J < 0:
        raise ValueError("Impossible root mass or inverse moment")
    mu = inverse_moments(n, f, data)
    P, D = quadrature((J, 1 - delta, *mu[1:]))
    check((not P and not J) or P[0] == J * D[0], "constant term")
    off = [(J * b - (P[i] if i < len(P) else 0)) / delta for i, b in enumerate(D) if i]
    side = path_rates(off, D)
    check((side[0][0] if side else R(0)) == J / delta, "entrance rate")
    return Plan(n, f, ((delta, side),) * n)


def boundary_pair(n, f, data, delta):
    """Minimum or infimum escape at a prescribed positive root mass."""
    f, delta = rational(f), rational(delta)
    data = tuple(data)
    bounds = root_bounds(n, f, data)
    if not 0 < delta <= bounds.zero_mass:
        raise ValueError("Root mass outside the permissible interval")
    mu = inverse_moments(n, f, data)
    if delta == bounds.zero_mass:
        if not bounds.attained:
            raise ValueError("The maximum mass is unattained for a strict even list")
        return bounds.forward, bounds.ring_escape, True
    if not strict(mu):
        raise ValueError("The singular list fixes the mass")
    size = len(mu) // 2
    b = [1 - delta, *mu[1:size]]
    x = solve_pos(hankel(mu, size, 1), b)
    J = sum(a * t for a, t in zip(x, b, strict=True))
    return n * (n * f + 1) / (2 * delta), (n * n * f + J) / delta, len(mu) % 2 == 0


def inverse_constants(n, f, data):
    """Radau data governing the time cost of a strict even prefix."""
    bounds = root_bounds(n, f, data)
    if bounds.attained:
        raise ValueError("Use a strict even list")
    mu = inverse_moments(n, f, data)
    if len(mu) == 2:
        return bounds, R(0), mu[1]
    delta, path = split_moments(mu[:-1])
    a, b = transfer(path)
    missing = mu[-1] + delta * series(a, b, len(mu))[-1]
    check(missing > 0, "positive last excess")
    return bounds, b[-2] / b[-1], missing * (b[0] / b[-1]) ** 2


def approach(n, f, data, epsilon):
    """Sharp first-order balance with one extra state, at rational f.

    The last path has one more pole. All graph rates and all prescribed
    cumulants are exact. Choose a smaller epsilon if positivity fails.
    """
    from skellam import FluxPlan
    from realize import quadrature, path_rates

    f, epsilon = map(rational, (f, epsilon))
    data = tuple(map(rational, data))
    lim, inv_sum, _ = inverse_constants(n, f, data)
    a = n**3 * f / lim.zero_mass
    b = (lim.ring_escape + 2 * inv_sum) / lim.zero_mass
    slope = (n - 1) * b / (n * a)
    p = (R(1, n) - slope * epsilon / (n - 1),) * (n - 1) + (R(1, n) + slope * epsilon,)
    if epsilon <= 0 or min(p) <= 0:
        raise ValueError("Choose a smaller positive epsilon")
    qs = ((n * f - 1) / (n * f + 1),) * n
    mu = common(qs, data, p)
    if not strict(mu):
        raise ValueError("Reduce epsilon to keep the common moments strict")
    low = split_moments(mu[:-1]) if len(mu) > 2 else (R(1), ())
    last = -low[0] * series(*transfer(low[1]), len(mu))[-1]
    high = last + (mu[-1] - last) / p[-1]
    delta = low[0] - epsilon
    if delta <= 0:
        raise ValueError("Reduce epsilon to keep a positive root probability")
    A, B = quadrature((1 - delta, *mu[1:-1], high))
    branch = path_rates([v / delta for v in A], B)
    plan = FluxPlan(qs, p, (low,) * (n - 1) + ((delta, branch),))
    check(plan.size == lim.states, "minimal rate-approach size")
    return plan


def longest(plan):
    """Bound the longest hidden time by two power sums.

    The denominator is proportional to product(1+t_i*z). The maximum
    t_i is between sum(t_i^2)/sum(t_i) and sum(t_i).
    """
    lo = hi = R(0)
    for _, path in plan.rules:
        if path:
            _, v = transfer(path)
            s = v[1] / v[0]
            p = v[2] / v[0] if len(v) > 2 else 0
            lo = max(lo, s - 2 * p / s)
            hi = max(hi, s)
    return Box(lo, hi)


def dyadic(q, n, bits):
    a, b = root_interval(q, n, bits)
    P = 1 << bits
    return Box(R((P * a) // 1, P), R(-((-P * b) // 1), P))


def bound(q, n, v=ladder.DEFAULT, bits=100):
    """A rigorous interval enclosing Gamma_n for a feasible staircase period."""
    q = bias(q)
    v = ladder.validate(v)
    if not isinstance(n, int) or n < 2 or not isinstance(bits, int) or bits < 8:
        raise ValueError("Use n >= 2 and at least eight bits")
    if not ladder.before(q, n, v):
        raise ValueError("Infeasible period")
    while True:
        u = dyadic(q, n, bits)
        if u.hi < 1:
            f = (1 + u) / (n * (1 - u))
            m = R(3, 2) - f / 2
            e = box(v + R(1, 6 * n * n)) - f**2 / 4
            if m.lo > 0 and e.lo > 0:
                s = m * m + e
                return (n * n * f * s + m**3 / s) / e
        bits *= 2


def equal(q, n, v, other=None, cap=None):
    """Resolve exact ties by polynomial signs at the positive root."""
    import sympy as sp

    power = lcm(n, other) if other else n
    degree = 5 * (power // n + (power // other if other else 0))
    # If x=Q^(1/power) has degree d, its norm has magnitude Q^(d/power).
    # This rational number forces power/gcd(d,power) <= log2(denominator Q).
    if power > degree * q.denominator.bit_length():
        return False
    z = sp.Symbol("z")

    def fraction(k):
        r = z ** (power // k)
        a, b = 1 + r, k * (1 - r)
        m = 3 * b - a
        e = (v + R(1, 6 * k * k)) * 4 * b**2 - a**2
        s = e + m**2
        return k * k * a * s**2 + 2 * b**2 * m**3, b * e * s

    a, b = fraction(n)
    g, h = fraction(other) if other else (cap, 1)
    F = sp.Poly(a * h - b * g, z, domain=sp.QQ)
    check(not F.is_zero and F.degree() <= degree, "comparison polynomial")
    common_root = sp.gcd(F, sp.Poly(z**power - q, z, domain=sp.QQ))
    return common_root.count_roots(0, 1) > 0


def compare(q, n, v, *, other=None, cap=None):
    """Compare the infimum at n with the one at other or a rational cap."""
    q = bias(q)
    v = ladder.validate(v)
    if (other is None) == (cap is None):
        raise ValueError("Choose one comparison")
    if cap is not None:
        cap = rational(cap)
    if other == n:
        return 0
    bits = 80
    while True:
        a = bound(q, n, v, bits)
        b = bound(q, other, v, bits) if other is not None else box(cap)
        if a.hi < b.lo:
            return -1
        if b.hi < a.lo:
            return 1
        if bits == 160 and equal(q, n, v, other, cap):
            return 0
        bits *= 2


@dataclass(frozen=True)
class Optimum:
    shortest: int
    best: int
    tie: bool
    escape: Box

    @property
    def fourth_size(self):
        """Least total size allowing arbitrarily close approach at order four."""
        return 2 * self.best + 1


def optimize(q, v=ladder.DEFAULT):
    """Find the least optimizing period with exact comparisons.

    On the main staircase a strictly convex function of n^(-2) gives
    unimodality. A finite scan is used in the stronger-drive region.
    """
    q = bias(q)
    v = ladder.validate(v)
    step = ladder.staircase(q, v)
    if step is None:
        return None
    first = step.ring
    if step.attachments == 1:
        best = first
        tie = False
        j = first + 1
        while j < bound(q, best, v).hi:
            cmp = compare(q, j, v, other=best)
            if cmp < 0:
                best = j
                tie = False
            elif cmp == 0:
                tie = True
            j += 1
    else:

        def descending(j):
            return compare(q, j, v, other=j + 1) > 0

        lo, hi = first - 1, first
        while descending(hi):
            lo, hi = hi, hi * 2
        while hi - lo > 1:
            m = (lo + hi) // 2
            if descending(m):
                lo = m
            else:
                hi = m
        best = hi
        tie = compare(q, best, v, other=best + 1) == 0
    return Optimum(first, best, tie, bound(q, best, v, max(120, 5 * best.bit_length() + 72)))


def cutoff(q, cap, v=ladder.DEFAULT, order=4):
    """Whether any staircase graph has every total escape rate <= cap."""
    if order not in (3, 4):
        raise ValueError("Use order three or four")
    j = optimize(q, v)
    if j is None:
        return False
    verdict = compare(q, j.best, v, cap=cap)
    return verdict < 0 or order == 3 and verdict == 0


def small_budget(q, v=ladder.DEFAULT):
    """Necessary lower bound at most one state above the minimum total.

    Applies on the main staircase, using either three or four observations.
    """
    q = bias(q)
    v = ladder.validate(v)
    step = ladder.staircase(q, v)
    if not step or step.attachments == 1:
        raise ValueError("Select an interior or left-end point of a step n>=2")
    n = step.ring
    bits = max(96, 6 * n.bit_length() + 48)
    while True:
        u = dyadic(q, n, bits)
        if u.hi < 1:
            T = ((1 + u) / (n * (1 - u))) ** 2 / 4 - R(1, 6 * n * n)
            if T.hi < v:
                return (R(81, 100) - 3 * T) * n / (2 * (v - T))
        bits *= 2


def star_plan(qs, v=ladder.DEFAULT, order=4, part=R(99, 100)):
    """Exact rational rates approaching the envelope using stars.

    The supplied ratios must yield strict common moments. 'part' tends
    to one from below. Only one site needs two leaves at order four.
    """
    if order not in (3, 4):
        raise ValueError("Use order 3 or 4")
    qs = tuple(map(bias, qs))
    part = rational(part)
    n = len(qs)
    if n < 2 or not 0 < part < 1:
        raise ValueError("Need n >= 2 and 0 < part < 1")
    mu = common(qs, ladder.data(v)[: order - 1])
    if not strict(mu):
        raise ValueError("Use strict common moments")
    m, s = mu[1:3]
    x = s / m
    rules = [[(m / x, x)] for _ in range(n)]
    if order == 4:
        high = s * s / m + n * (mu[3] - s * s / m)
        a = m + part * (x - m)
        b = (high - a * s) / (s - m * a)
        p = (m * b - s) / (a * (b - a))
        w = (s - m * a) / (b * (b - a))
        check(0 < p and 0 < w and p + w < 1 and m < a < x < b, "final rule")
        check(
            (p * a + w * b, p * a * a + w * b * b, p * a**3 + w * b**3) == (m, s, high),
            "last three moments",
        )
        rules[-1] = [(p, a), (w, b)]
    return make_star(qs, rules)


def make_star(qs, rules):
    n = len(qs)
    delta = [(1 - sum(p for p, t in nodes)) / n for nodes in rules]
    edges = []
    pos = n
    for i, q in enumerate(qs):
        j = (i + 1) % n
        edges.extend(
            [
                (i, j, 1 / ((1 - q) * delta[i]), int(j == 0)),
                (j, i, q / ((1 - q) * delta[j]), -int(j == 0)),
            ]
        )
        for weight, t in rules[i]:
            edges.extend([(i, pos, weight / (n * delta[i] * t), 0), (pos, i, 1 / t, 0)])
            pos += 1
    return pos, tuple(edges)


def peak(graph):
    n, edges = graph
    exits = [R(0)] * n
    for i, j, u, _ in edges:
        check(0 <= i < n and 0 <= j < n and u > 0, "positive arc")
        exits[i] += u
    return max(exits)


def under_cap(q, n, cap, v=ladder.DEFAULT, order=4):
    """Construct an exact rational graph below any strict feasible cap at n."""
    q, cap = bias(q), rational(cap)
    if order not in (3, 4) or compare(q, n, v, cap=cap) >= 0:
        raise ValueError("Need a strict cap for this length and order")
    bits = 8
    while True:
        a, b = root_interval(q, n, bits)
        u = ((a + b) / 2).limit_denominator(1 << (bits // 2))
        if 0 < u < 1 and (power := u ** (n - 1)) > q:
            qs = (u,) * (n - 1) + (q / power,)
            if strict(common(qs, ladder.data(v)[: order - 1])):
                graph = star_plan(qs, v, order, 1 - R(1, 2 ** (bits // 2)))
                if peak(graph) < cap:
                    return graph
        bits *= 2


EXAMPLE = R(1, 9) - R(1, 10**8)


def common_time(qs, d, v=ladder.DEFAULT, a=None):
    """Use a common low time and put all slow weight at the last site.

    The first n-1 sites have zero atom d. If a is omitted the first
    moments are identical. A prescribed a can also compensate for
    unequal first moments. All inputs to this construction are rational.
    """
    qs = tuple(map(bias, qs))
    n = len(qs)
    q = prod(qs)
    d = rational(d)
    _, m, s, h = common(qs, ladder.data(v))
    if not 0 < d < 1 or m <= 0:
        raise ValueError("Need a zero mass in (0,1) and a positive first moment")
    a = m / (1 - d) if a is None else rational(a)
    if a <= 0:
        raise ValueError("Choose a positive time")
    m0 = (1 - d) * a
    m1 = n * m - (n - 1) * m0
    means = [m0] * (n - 1) + [m1]
    arcs = {}
    for i in range(n - 1):
        u = R(1)
        for j in range(i + 1, n):
            u *= qs[j - 1]
            arcs[i, j] = u
    pair = {ij: (1 - u) * (1 - q / u) / (1 - q) for ij, u in arcs.items()}
    # Restore z^3 in the transfer polynomial before adjusting z^4.
    s0 = a * m0
    s1 = (
        n * s
        - (n - 1) * s0
        + sum(c * (means[i] + means[j] - 2 * m) for (i, j), c in pair.items()) / n
    )
    seconds = [s0] * (n - 1) + [s1]
    last = (
        n * h
        - (n - 1) * a * s0
        + sum(
            c * (seconds[i] + seconds[j] - 2 * s + means[i] * means[j] - m * m)
            for (i, j), c in pair.items()
        )
        / n
    )
    if m0 != m and n > 3:
        for (i, j), u in arcs.items():
            for l in range(j + 1, n):
                triple = (1 - u) * (1 - arcs[j, l]) * (1 - q / arcs[i, l]) / (1 - q)
                last -= triple * (means[i] + means[j] + means[l] - 3 * m) / n**2
    if s1 <= a * m1:
        raise ValueError("The low time is too large")
    b = (last - a * s1) / (s1 - a * m1)
    if not b > a or not m1 * b > s1:
        raise ValueError("Choose a different low time or root mass")
    p = (m1 * b - s1) / (a * (b - a))
    w = (s1 - m1 * a) / (b * (b - a))
    if min(p, w, 1 - p - w) <= 0:
        raise ValueError("The required final weights are not positive")
    rules = [[(1 - d, a)]] * (n - 1) + [[(p, a), (w, b)]]
    return make_star(qs, rules), b


def seven():
    """The exact rate-capped example. Return graph and largest leaf time."""
    u = R(".480749842")
    return common_time((u, u, EXAMPLE / u**2), R(".00086630135"))


def slow_floor():
    """Universal lower bound on the longest forest time in the displayed example."""
    q = EXAMPLE
    u = dyadic(q, 3, 160)
    f = (1 + u) / (3 * (1 - u))
    m = R(3, 2) - f / 2
    s = R(59, 24) - R(3, 2) * f + R(1, 54)
    h = R(225, 16) + R(1, 12) - R(775, 216) * f
    root = dyadic(q, 2, 160)
    # The escape ceiling forces delta >= d by Cauchy-Schwarz.
    d = R(".00086630134396")
    check((9 * f + (1 - d) ** 2 / m).lo > 11000 * d, "necessary lower mass")
    a = m / (1 - d)
    check((s - a * m).lo > 0 and (h - 2 * a * s + a * a * m).lo > 0, "tail variance")
    return (h - 2 * a * s + a * a * m) / (s - a * m) - (1 + root) / (1 - root)


def test_example():
    q = EXAMPLE
    opt = optimize(q)
    check(opt.shortest == 2 and opt.best == 3 and not opt.tie, "optimal ring")
    check(10472 < opt.escape.lo < opt.escape.hi < 10473, "global rate")
    fourth, second = bound(q, 4), bound(q, 2)
    check(15148 < fourth.lo < fourth.hi < 15149, "four-site period")
    check(296296305 < second.lo < second.hi < 296296306, "two-site period")
    check(small_budget(q).lo > 10962966, "one additional state does not suffice")
    check(slow_floor().lo > 210431, "unavoidable slow return")
    graph, longest = seven()
    n, edges = graph
    check(n == 7 and longest < 210435 and peak(graph) < 11000, "capped seven")
    check(count(n, edges, 4) == target(ladder.data()), "capped observations")
    rates = {(i, j): r for i, j, r, _ in edges}
    check(
        prod(rates[(i + 1) % 3, i] / rates[i, (i + 1) % 3] for i in range(3)) == q,
        "exact affinity",
    )
    returns = [1 / r for i, j, r, _ in edges if i >= 3]
    check(max(returns) == longest, "leaf spectrum")
    return graph


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("Q", nargs="?", default=str(EXAMPLE))
    parser.add_argument("--variance", default="5/24")
    parser.add_argument("--cap", help="optional rational upper bound on all exit rates")
    args = parser.parse_args()
    ans = optimize(args.Q, args.variance)
    if ans is None:
        print("No feasible graph")
    else:
        print("Shortest ring", ans.shortest)
        print("Least period minimizing the rate infimum", ans.best)
        print("Smallest size approaching the infimum through K", ans.fourth_size)
        print("Rate infimum (approx.)", float(ans.escape.middle()))
        if args.cap:
            print("Feasible through K with this cap", cutoff(args.Q, args.cap, args.variance))
