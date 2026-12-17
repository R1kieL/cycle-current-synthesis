"""Exact replays of the rate envelope, the critical period and the capped graph."""

import argparse
import csv
from fractions import Fraction as R
from io import StringIO
from math import prod
from pathlib import Path

import kinetics as k
import ladder
import rational_plan
from cycle import target, ratios
from drive import small_plan, observations, from_f
from generator import count
from skellam import direct, FluxPlan

from realize import check

FILE = Path(__file__).resolve().parent / "data" / "capped-seven.csv"


def capture():
    out = StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["source", "destination", "increment", "rate_numerator", "rate_denominator"])
    for i, j, r, t in sorted(k.test_example()[1]):
        w.writerow([i, j, t, r.numerator, r.denominator])
    return out.getvalue()


def read_capped():
    text = FILE.read_text(encoding="utf-8")
    check(capture() == text, "capped rate data")
    edges = []
    for row in list(csv.reader(StringIO(text)))[1:]:
        i, j, t, a, b = map(int, row)
        edges.append((i, j, R(a, b), t))
    rates = {(i, j): u for i, j, u, t in edges}
    check(len(rates) == len(edges) == 14 and min(rates.values()) > 0, "positive edges")
    check(
        prod(rates[(j + 1) % 3, j] / rates[j, (j + 1) % 3] for j in range(3)) == k.EXAMPLE, "drive"
    )
    check(count(7, edges, 4) == (1, 3, R(49, 4), 300), "four cumulants")
    peak = max(sum(v for a, b, v, t in edges if a == i) for i in range(7))
    check(R("10999.9999") < peak < 11000, "maximal escape")
    times = []
    for i in range(3, 7):
        dest = [(j, r) for (a, j), r in rates.items() if a == i]
        check(len(dest) == 1 and dest[0][0] < 3, "four separate leaves")
        times.append(1 / dest[0][1])
    check(210434 < max(times) < 210435, "longest mean return")
    check(R("1.70e-17") < min(rates.values()) < R("1.71e-17"), "minimal edge rate")
    print("Capped seven-state example, peak", float(peak), "longest time", float(max(times)))


def reject(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise ArithmeticError("An excluded pair was accepted")


def inspect(plan, n):
    edges = list(plan.edges())
    exits = [sum(r for i, j, r, t in edges if i == u) for u in range(n)]
    forward = [r for i, j, r, t in edges if i < n and j == (i + 1) % n and t == int(j == 0)]
    check(len(forward) == n, "forward ring")
    return exits, forward


def envelopes(extended):
    tests = near = 0
    for n in (2, 3, 5) if extended else (2, 3):
        f = R(2, n)
        for L in range(2, 9 if extended else 7):
            mu = tuple(sum(R(i**j, 5) for i in range(5)) for j in range(L))
            data = observations(n, f, mu)
            bounds = k.root_bounds(n, f, data)
            plan = small_plan(n, f, data)
            exits, forward = inspect(plan, n)
            check(bounds.states == plan.size and bounds.attained == bool(L % 2), "extreme size")
            check(
                (prod(forward) == bounds.forward**n) == bounds.attained
                and (max(exits) == bounds.ring_escape) == bounds.attained,
                "boundary attainment",
            )
            d = bounds.zero_mass * R(2, 3)
            g, u, closed = k.boundary_pair(n, f, data, d)
            check(closed == bool((L + 1) % 2), "inverse-moment boundary parity")
            for b in (u, u + 1, u - 1):
                if b < u or b == u and not closed:
                    reject(k.pair_plan, n, f, data, g, b)
                else:
                    example = k.pair_plan(n, f, data, g, b)
                    e, a = inspect(example, n)
                    check(
                        all(v == g for v in a) and all(v == b for v in e), "two prescribed rates"
                    )
                    check(direct(example, L) == target(data), "moment pair replay")
                    tests += 1
            if L % 2:
                check(
                    k.pair_plan(n, f, data, bounds.forward, bounds.ring_escape).size == plan.size,
                    "odd endpoint",
                )
                reject(k.pair_plan, n, f, data, bounds.forward, bounds.ring_escape + 1)
            else:
                reject(k.pair_plan, n, f, data, bounds.forward, bounds.ring_escape)
                lim, J, E = k.inverse_constants(n, f, data)
                product = (lim.ring_escape + 2 * J) * E / lim.zero_mass
                example = k.approach(n, f, data, R(1, 10**7))
                x = k.longest(example)
                e = max(inspect(example, n)[0]) - lim.ring_escape
                check(
                    0 < e and R(".999") < e * x.lo / product <= e * x.hi / product < R("1.001"),
                    "rate and time product",
                )
                check(direct(example, L) == target(data), "exact correction")
                near += 1
        data = observations(n, f, (1, 1, 2, 4, 8, 16))
        ans = k.root_bounds(n, f, data)
        check(ans.zero_mass == R(1, 2) and ans.attained and ans.states == 2 * n, "singular rule")
        reject(k.boundary_pair, n, f, data, R(1, 4))
        check(k.pair_plan(n, f, data, ans.forward, ans.ring_escape).size == 2 * n, "singular cost")
    print(tests, "prescribed rate pairs and", near, "near-boundary time products")


def heterogeneous(extended):
    """Recover a nonuniform pair of mean rates from the full graph."""
    tests = 0
    for n in (2, 3, 4, 7) if extended else (2, 3):
        f = R(2, n)
        # Product of the flux ratios is 3^(-n). The common factor in
        # forward rates cancels after normalizing the stationary mass.
        qs = (R(1, 2), R(2, 9)) + (R(1, 3),) * (n - 2)
        scales = [R(2), R(1, 2)] + [R(1)] * (n - 2)
        for offset in range(3):
            mass = []
            rules = []
            for i in range(n):
                branch = tuple((R(i + 1, j + 3), R(j + 1, i + 2)) for j in range((i + offset) % 3))
                power = norm = R(1)
                for a, b in branch:
                    power *= a / b
                    norm += power
                rules.append((1 / norm, branch))
                mass.append(norm * scales[i] / (1 - qs[i]))
            g = sum(mass)
            graph = FluxPlan(qs, tuple(t / g for t in mass), tuple(rules))
            exits, forward = inspect(graph, n)
            check(prod(qs) == from_f(n, f) and prod(forward) == g**n, "original pair")
            check(len(set(forward)) > 1 and len(set(exits)) > 1, "nonuniform input")
            r = sum(exits) / n
            L = 7 + offset
            original = direct(graph, L)
            data = ratios(original)
            replica = k.pair_plan(n, f, data, g, r)
            other, speeds = inspect(replica, n)
            check(other == [r] * n and speeds == [g] * n, "uniform replacement")
            check(direct(replica, L) == original, "joint preservation of rates and cumulants")
            tests += 1
    for n in (2, 3, 4, 5):
        qs = tuple(R(j + 1, 6 * j + 8) for j in range(n))
        _, m, s, _ = k.common(qs, ladder.data())
        d = (1 - m * m / s) / 2
        graph, _ = k.common_time(qs, d, a=(m + R(1, 10**5)) / (1 - d))
        check(count(*graph, 4) == target(ladder.data()), "unequal first and second moments")
    print(tests, "heterogeneous rate pairs recovered from generators and four shared-time rules")


def periods(extended):
    q = R(8, 25) ** 2
    f = R(33, 34)
    check(from_f(2, f) == q, "rational radical")
    rate = k.root_bounds(2, f, ladder.data()).ring_escape
    check(k.compare(q, 2, ladder.DEFAULT, cap=rate) == 0, "exact equality")
    check(k.cutoff(q, rate, order=3) and not k.cutoff(q, rate, order=4), "open versus closed cap")
    check(k.optimize(".112") is None, "global exclusion")
    for v in (R(1, 5), ladder.DEFAULT, R(1, 4)) if extended else (ladder.DEFAULT,):
        for n in (2, 3, 5, 7, 15, 26):
            q = ladder.example(n, v)
            opt = k.optimize(q, v)
            vals = [(k.bound(q, j, v), j) for j in range(n, 2 * n + 5)]
            best = min(vals, key=lambda pair: pair[0].middle())
            check(
                best[1] == opt.best and all(x.lo > best[0].hi for x, i in vals if i != opt.best),
                "literal period scan",
            )
            check(k.compare(q, 2 * n + 5, v, other=2 * n + 4) > 0, "rising beyond scan")
    for q, best in ((k.EXAMPLE, 3), ("1/9", 3), (".1118", 7), (".11181", 8)):
        ans = k.optimize(q)
        check(ans.best == best, "displayed optima")
        cap = R(ans.escape.hi // 1 + 1)
        graph = k.under_cap(q, best, cap)
        check(graph[0] == ans.fourth_size and k.peak(graph) < cap, "strict upper bound")
        check(count(*graph, 4) == target(ladder.data()), "fixed four")
    sample = k.optimize(".11181708")
    first = k.bound(".11181708", 20)
    check((sample.shortest, sample.best, sample.tie) == (20, 26, False), "displayed periods")
    check(29890418335 < first.lo < first.hi < 29890418336, "shortest period rate")
    check(7121038012 < sample.escape.lo < sample.escape.hi < 7121038013, "optimal period rate")
    large = k.optimize(ladder.example(10**9))
    check(large.best == 1316074012 and large.fourth_size == 2632148025, "billion-site comparison")
    print("Rational comparisons, literal scans, exact caps and billion-site optimization")


def audit(extended=False):
    read_capped()
    rational_plan.audit(extended)
    envelopes(extended)
    heterogeneous(extended)
    periods(extended)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the rational rate CSV")
    args = parser.parse_args()
    if args.write:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_text(capture(), encoding="utf-8", newline="\n")
    audit(True)
