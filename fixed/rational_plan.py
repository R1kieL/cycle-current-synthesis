"""Exact rates for rational observations and rational Q = exp(-A).

The construction does not require a rational nth root of Q. It attains
the general upper bound for L >= 3 or better. At L = 2 it uses at most
one extra state above the prescribed ring. It is optimal on the displayed
drive staircase. It is not a general minimization routine.
"""

from fractions import Fraction as R
from math import prod

from drive import bias, works, root_interval, rational_radical, observations, corrected_rules
from skellam import FluxPlan, single, single_plan, direct, ring_bias
from cycle import target, strict
from realize import check, rational, compose, revert


def transfer_polynomial(qs, L, masses=None):
    """Coefficients of G_1 with D_i=p_i*z. Site masses default to 1/n."""
    qs = tuple(map(bias, qs))
    n = len(qs)
    if n < 2 or not isinstance(L, int) or L < 2:
        raise ValueError("Expected at least two edge ratios and L >= 2")
    masses = tuple(map(rational, masses)) if masses is not None else (R(1, n),) * n
    if len(masses) != n or min(masses) <= 0 or sum(masses) != 1:
        raise ValueError("Positive normalized site masses required")
    unit = [R(1)] + [R(0)] * L
    zero = [R(0)] * (L + 1)

    def column(a, b, q, p):
        v = [b[0]] + [b[j] + a[j - 1] * p for j in range(1, L + 1)]
        return [t + (1 - q) * y for t, y in zip(a, v, strict=True)], [q * y for y in v]

    a, b, c, d = unit, zero, zero, unit
    for q, p in zip(qs, masses, strict=True):
        a, c = column(a, c, q, p)
        b, d = column(b, d, q, p)
    Q = prod(qs)
    check(a[0] + d[0] == 1 + Q and a[1] + d[1] == 1 - Q, "polynomial normalization")
    return [R(0)] + [(a[j] + d[j]) / (1 - Q) for j in range(1, L + 1)]


def common(qs, data, masses=None):
    """Formal inverse of the bare transfer, followed by the measured series."""
    qs = tuple(map(bias, qs))
    obs = tuple(map(rational, data))
    v = single(prod(qs), obs)
    L = len(v)
    F = transfer_polynomial(qs, L, masses)
    observed = [R(0)] + [(-1) ** j * x for j, x in enumerate(v)]
    U = compose(revert(F, L + 1), observed, L + 1)
    check(compose(F, U, L + 1) == observed, "inverse transfer")
    return tuple((-1) ** j * w for j, w in enumerate(U[1:]))


def construct(qs, data):
    """Use the specified stationary reverse/forward flux ratios or raise."""
    qs = tuple(map(bias, qs))
    return correction(qs, common(qs, data))


def correction(qs, mu):
    n = len(qs)
    p = (R(1, n),) * n
    return FluxPlan(qs, p, corrected_rules(n, mu))


def at_period(n, q, data):
    """Exact rates at a feasible period n. The loop stops by strict openness."""
    q = bias(q)
    data = tuple(map(rational, data))
    if not works(n, q, data):
        raise ValueError("The requested period is not feasible at this drive")
    root = rational_radical(q, n)
    if root is not None:
        return construct((root,) * n, data)
    bits = 6
    while True:
        lo, hi = root_interval(q, n, bits)
        u = ((lo + hi) / 2).limit_denominator(1 << (bits // 2))
        if 0 < u < 1 and (power := u ** (n - 1)) > q:
            qs = (u,) * (n - 1) + (q / power,)
            mu = common(qs, data)
            if strict(mu):
                return correction(qs, mu)
        bits *= 2


def staircase(q, v="5/24", order=4):
    """Optimal rational paths for the constant-observation staircase."""
    import ladder

    if order not in (3, 4):
        raise ValueError("Use order 3 or 4")
    step = ladder.staircase(q, v)
    if step is None:
        raise ValueError("No ring works at this drive")
    data = ladder.data(v)[: order - 1]
    if step.attachments == 1:
        plan = single_plan(q, data)
    else:
        plan = at_period(step.ring, q, data)
    check(plan.size == (step.third if order == 3 else step.fourth), "staircase size")
    return plan


def audit(extended=False):
    from drive import inverse_moments, worst

    total = 0
    qs = (R(1, 2), R(1, 2), R(4, 9))
    check(tuple(transfer_polynomial(qs, 4)) == (0, 1, R(43, 288), R(5, 864), 0), "worked transfer")
    check(
        common(qs, (3, R(49, 4), 100))
        == (1, R(295, 288), R(43549, 41472), R(256404887, 23887872)),
        "worked moments",
    )
    for val in ("1/10", "11/100", "1/9", "0.1118", "0.11181"):
        for order in (3, 4):
            plan = staircase(val, order=order)
            check(ring_bias(plan) == R(val), "exact prescribed bias")
            check(
                direct(plan, order) == target((3, R(49, 4), 100)[: order - 1]),
                "exact fixed observations",
            )
            total += 1
    for n in (2, 3, 5):
        for L in range(2, 10 if extended else 7):
            mu = tuple(sum(R(i**j, 8) for i in range(8)) for j in range(L))
            f = R(2, n)
            obs = observations(n, f, mu)
            check(common((R(1, 3),) * n, obs) == inverse_moments(n, f, obs), "uniform inverse")
            # For a non-power Q, use a slightly stronger drive than 3^(-n).
            q = R(19, 20 * 3**n)
            check(rational_radical(q, n) is None, "irrational edge ratio")
            plan = at_period(n, q, obs)
            check(plan.size == (n + 1 if L == 2 else worst(n, L)), "strict count")
            check(
                ring_bias(plan) == q and direct(plan, L) == target(obs), "all-rational generator"
            )
            total += 1
    print(total, "exact rational graphs with prescribed drive, including non-power inputs")


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("Q", nargs="?", default="1/9", help="exact rational between 0 and 1")
    cli.add_argument("--variance", default="5/24")
    cli.add_argument("--order", type=int, choices=(3, 4), default=4)
    args = cli.parse_args()
    try:
        graph = staircase(args.Q, args.variance, args.order)
    except (ValueError, ZeroDivisionError) as exc:
        cli.error(str(exc))
    print("States", graph.size)
    print("Stationary flux ratios", *(str(u) for u in graph.q))
    print("Cumulants", *(str(u) for u in direct(graph, args.order)))
    print("Source, destination, rate, increment")
    for edge in graph.edges():
        print(*edge)
