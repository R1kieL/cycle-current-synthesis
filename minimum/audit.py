"""Exact independent checks for the reduced profiles and the two-leaf transition."""

from fractions import Fraction as Q
from random import Random

import sympy as sp

import counts as ct
from realize import check
from profiles import classify, third_gate
from budget import gates
from dual import support
from periods import all_periods
from leafbound import pole_cap, spectral_exclusion
from orders import power_data
from threshold import endpoint, limiting_constant


def sample(weights, positions, surplus=0):
    v = [sum(a * b**j for a, b in zip(weights, positions, strict=True)) for j in range(1, 5)]
    den = v[0]
    data = [Q(val, den**j) for j, val in enumerate(v, 1)]
    data[-1] += surplus
    return power_data([y / j for j, y in enumerate(data, 1)])


def gate_comparisons():
    # Compare the sextic decision to the original matrix inequalities
    # on every case here, without a solver timeout.
    rng = Random(18572)
    cases = []
    for n in range(2, 10):
        g = n - 1
        for _ in range(7):
            f = Q(rng.randint(1, 12), rng.randint(1, 9))
            s = f * f * Q(rng.randrange(-5, 15), 10)
            k = f * f * Q(rng.randrange(-30, 35), 10)
            cases.append((n, g, (f, s, k)))
        for t in (0, 1):
            for add in (Q(-1, 1000), Q(0), Q(1, 1000)):
                cases.append((n, g, sample((n - t, -g, g + t), (1, 3, 8), add)))
        if g > 1:
            # alpha=0 and one plain middle coordinate. These must be kept.
            cases.append((n, g, sample((1 - g, g), (1, 2), Q(1, 1000))))
        f = Q(1, n - 1)
        cases.extend([(n, g, (f, f * f, z * f * f)) for z in (1, 2)])
    for n, g, d in cases:
        profile = classify(ct.inverse_powers(d)[1:], n, g)
        check(bool(profile) == ct.gate_inequalities(d, n, g, 0), (n, g, d, profile))
        check(ct.fixed_gate(d, n, g) == bool(profile), "shortcut agreement")
    print(len(cases), "profile comparisons with the original inequalities passed.")

    # Arbitrary multiplicities, extra zero lengths and the sign lost on squaring.
    for n in range(3, 10):
        for g in range(1, n):
            for t in {0, n - g}:
                d = sample((n - t, -g, g + t), (2, 3, 5), Q(1, 10000))
                check(bool(classify(ct.inverse_powers(d)[1:], n, g)), "regular profile")
            for j in range(1, min(n - g, g - 1) + 1):
                d = sample((j - g, g), (2, 3), Q(1, 100))
                check(bool(classify(ct.inverse_powers(d)[1:], n, g)), "collapsed profile")
        for a in range(1, n - 1):
            d = sample((a, 1, n - 1 - a), (2, 5, 7), Q(1, 10**8))
            check(bool(classify(ct.inverse_powers(d)[1:], n, 1)), "bare profile")
    print("Additional signed, collapsed and bare profiles passed.")


def direct_third(n, g, f, q):
    """Exhaust every multiplicity using a separate radical calculation."""
    if f <= Q(1, n):
        return False
    for t in range(n - g + 1):
        if Q(1, t + g) >= f or t * f >= 1:
            continue
        f0 = sp.Rational(f.numerator, f.denominator)
        if t == 0:
            b = (f0 - sp.Rational(1, g)) / 2
        else:
            b = (1 - sp.sqrt((t + g) * (1 - t * f0) / g)) / t
        c = (1 + g * b) / (g + t)
        if sp.expand((g + t) * c**3 - g * b**3) < q:
            return True
    return q > f * f


def third_orders():
    rng = Random(7213)
    count = 0
    for n in range(2, 19):
        for g in range(1, n + 1):
            for f in (Q(1, n - 1), Q(rng.randint(1, 7), rng.randint(1, 20))):
                for q in (f * f, f * f * Q(rng.randrange(75, 106), 100)):
                    check(third_gate(n, g, f, q) == direct_third(n, g, f, q), (n, g, f, q))
                    count += 1
    print(count, "third-order comparisons with a direct radical scan passed.")


def check_periods():
    huge = (Q(1, 4), Q(0), -Q(3, 16) * (1 - Q(1, 10**8)))
    checks = [
        (("1/4", "1/100", "-3/20"), 58, 46, 46),
        (("1/4", 0, "-9/50"), 131, 110, 112),
        (huge, 400711522, 400236699, 400237465),
    ]
    for obs, cost, lo, hi in checks:
        a = all_periods(obs)
        check(a and (a.total, a.first, a.last) == (cost, lo, hi), "complete optimal interval")
    for n in range(lo - 1, hi + 2):
        check(
            n + gates(10**8, n, bits=84)[0] == cost + int(n < lo or n > hi),
            "independent integer bisection",
        )
    for x, rows in [
        (checks[0][0], [(42, 28044, 17661), (46, 11964, 1091), (47, 11025, 809)]),
        (checks[1][0], [(111, 19819, 1048), (112, 18856, 885)]),
    ]:
        for n, r, b in rows:
            row = support(x, n)
            for v, z in ((r, row.height2), (b, row.slope2)):
                check(Q(v, 1000) ** 2 < z.lo <= z.hi < Q(v + 1, 1000) ** 2, "table enclosure")
    for n, r, b in [
        (lo - 1, "474824.000953", "1.002433"),
        (lo, "474822.998523", "1.002427"),
        (400237081, "474440.534430", "1.000005"),
        (400237082, "474439.534429", "0.999998"),
        (hi, "474056.998618", "0.997579"),
        (hi + 1, "474056.001041", "0.997573"),
    ]:
        row = support(huge, n)
        for v, z in ((r, row.height2), (b, row.slope2)):
            check(
                (Q(v) - Q(1, 10**6)) ** 2 < z.lo <= z.hi < (Q(v) + Q(1, 10**6)) ** 2, "large table"
            )
    print("All three optimal-period intervals, tables and 769 integer checks passed.")


def check_threshold():
    for k, want in [("1", 4), ("1.53", 4), ("1.531", 5)]:
        result = ct.costs((1, 1, k))
        check(result.exact and result.lower == want, "two-channel boundary")
    for k, want in [(".34", 5), (".34250225084898", 5), (".34250225084899", 6)]:
        result = ct.costs(("1/2", "1/4", k))
        check(result.exact and result.lower == want, "exceptional finite-bias boundary")
    for m in (2, 3, 4, 5, 6, 10, 20, 50, 100, 1000, 15000):
        f = Q(1, m)
        for level, extra in [(0, 3), (Q(3, 25), 3), (Q(1, 2), 3), (Q(32, 9), 4), (4, 4)]:
            d = (f, f * f, f * f + level * f**3)
            ans = ct.costs(d)
            check(ans.exact and ans.lower == m + extra and ans.gate_cost == m + 3, (d, ans))
        a = endpoint(m)
        if m >= 3:
            for value, excess in ((a.lo, 3), (a.hi, 4)):
                result = ct.costs((f, f * f, f * f + value * f**3))
                check(result.exact and result.lower == m + excess, (m, value, result))
        check(a and Q(1, 2) < a.lo <= a.hi < 2, f"endpoint m={m}")
        check(
            endpoint(m, a.hi) is None and endpoint(m, a.lo - Q(1, 10**30)) is not None,
            "strict comparison by polynomial remainder",
        )
    for m, base in ((2, 706), (3, 1020), (10, 1621)):
        a = endpoint(m)
        check(Q(base, 1000) < a.lo <= a.hi < Q(base + 1, 1000), "finite endpoint")
    c = limiting_constant()
    check(Q("1.97028799516") < c.lo <= c.hi < Q("1.97028799517"), "asymptotic constant")
    for n, d in [
        (3, ("3/4", "3/4", 4)),
        (2, (1, "5/4", 4)),
        (2, (1, 1, 4)),
        (2, ("4/5", "3/4", 4)),
    ]:
        check(spectral_exclusion(n, n, d), "return-time obstruction")
        check(ct.costs(d).lower == 2 * n + 1, "extra leaf")
    for z in (Q(0), Q(1, 200)):

        def poly(x, z=z):
            return x * (x - 1) ** 2 * (x - Q(1, 4)) * (x - Q(1, 2)) - z * x - Q(1, 1000)

        check(
            [
                1 if poly(t) > 0 else -1 if poly(t) < 0 else 0
                for t in (0, Q(1, 8), Q(1, 4), Q(1, 2), Q(3, 4), 1, 2)
            ]
            == [-1, 1, -1, -1, 1, -1, 1],
            "five positive durations",
        )
    print("Reciprocal family, exact endpoints, exclusions and leading constant passed.")


def concentrated_checks(explicit, direct):
    """Use finite positive rational rates with significant residence on leaves."""
    from cycle import ratios

    total = active = 0
    for n in range(2, 10):
        for j in (1, 3, 11, 10000):
            for bias in (3, 10**6):
                p = [Q(1, n)] * n
                slopes = [Q(1, bias)] * n
                h = [v * j / (j + 1) for v in p]
                x = [Q(1, 2 * n) for i in range(n)]
                N, edges = explicit(p, slopes, h, x)
                d = ratios(direct(N, edges))
                _, f, q, _ = ct.inverse_powers(d)
                cap = pole_cap(n, n, f, q)
                check(ct.fixed_gate(d, n, n), "all-site attainable")
                check(third_gate(n, n, f, q), "third-order necessity")
                if cap is not None:
                    active += 1
                    check(max(x) < cap, "maximum return time")
                check(not spectral_exclusion(n, n, d), "no false spectral rejection")
                total += 1
    check(active > 0, "return-time tests exercised")
    print(total, "concentrated networks passed, with", active, "active return-time bounds.")


def run(explicit, direct):
    gate_comparisons()
    third_orders()
    check_periods()
    check_threshold()
    concentrated_checks(explicit, direct)
