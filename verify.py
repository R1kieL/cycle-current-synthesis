"""Reproduce both constructions with exact fractions. No files are downloaded."""
from fractions import Fraction as Q
from math import prod
from random import Random
from itertools import product
import argparse

from generator import count, transitions
from example import audit as twins
from realize import (Ring, check, cumulants, path_rates, quadrature,
                     search, synthesize, transfer)
from cycle import (Pencil, attainable, construct, fourth, minimum_period,
                   ratios, split_moments, strict, target)


def rejects(function, *args):
    try:
        function(*args)
    except (ValueError, TypeError):
        return
    raise ArithmeticError(("invalid input accepted", function, args))


def verify_path(ring, rho, f, y, side):
    expected = tuple(rho*z for z in target((f,)+tuple(y)))
    direct = count(len(ring.forward)+len(side), transitions(ring.forward, ring.reverse, side),
                   len(expected))
    check(expected == direct == cumulants(ring, side, len(expected)), "one-site generator")
    check(path_rates(*transfer(side)) == side, "continued fraction uniqueness")


def verify_network(graph, values):
    # Eliminate the outermost leaves first. All states and the marked link are retained.
    n = graph.order
    edges = [(n-1-i, n-1-j, rate, mark) for i, j, rate, mark in graph.edges()]
    check(all(v > 0 for i, j, v, m in edges), "finite positive rates")
    observed = count(n, edges, len(values)+1)
    check(observed == target(values), "direct full graph")
    return observed


def moment_problem():
    def vector(atoms, size):
        return tuple(sum(w*x**j for x, w in atoms) for j in range(size))

    cases = 0
    for r in range(6):
        x = [Q(2*i+1, i+2) for i in range(r)]
        nodes = [(a, Q(2, 2*r+1)) for a in x]+[(Q(0), Q(1, 2*r+1))]
        for length in range(2, 14):
            mu = vector(nodes, length)
            delta, side = split_moments(mu)
            check(len(side) == min(r, length//2), "shortest repeated path")
            if length > 2*r:
                check(delta == nodes[-1][1], "unique or largest zero mass")
            cases += 1
        if r:
            no_zero = vector([(a, Q(1, r)) for a in x], 2*r+1)
            rejects(split_moments, no_zero)
    for x in ((1, -1), (1, 1, 0), (1, 0, 1), (1, 0, 0, 1), (1, 1, 2, 3),
              (1, 1, 2, 4, 8, 17), (1, 1, 2, 4, 9), (1, 1, 1)):
        rejects(split_moments, x)
    for x in ((0, 1), (1, 0), (1, 1, 2, 2), (1, 0, 0, 0), (1, 2, 4, 9)):
        rejects(quadrature, x)
    rejects(construct, 3, "1/3", (2,))
    rejects(construct, 2, 2, [1.0])
    rejects(Ring.from_rates, [1]*3, [1]*3)
    print(f"Positive zero atom: {cases} rational moment tests plus singular and invalid inputs.")


def fixed_boundaries():
    checks = 0
    for n, f in ((2, Q(3, 2)), (3, Q(1)), (4, Q(2, 5)), (9, Q(1, 3))):
        b = Q(1, n*n)
        value = (f, b, b, b*b, b*b, b**3, b**3)
        graph = construct(n, f, value)
        check(graph.order == n, "homogeneous equality")
        verify_network(graph, value)
        check(not attainable(n, f, (f, b, b+1)), "homogeneous fourth")
        check(not attainable(n, f, (f/2,)), "Fano obstruction")
        for F in (f+Q(1, 17), f+2, f+9):
            top, _ = fourth(n, f, F, 0)
            check(not attainable(n, f, (F, top)), "strict third ceiling")
            for S in (b, -1, top-Q(1, 73)):
                ceiling, floor = fourth(n, f, F, S)
                for i in (-1, 0, 1):
                    d = (F, S, floor+Q(i, 10**10))
                    check(attainable(n, f, d) == (i >= 0), "fourth boundary")
                    if i >= 0:
                        graph = construct(n, f, d)
                        check(len(graph.path) == i+1, "one or two repeated modes")
                        verify_network(graph, d)
                    checks += 1
                # At equality every higher coefficient is determined.
                graph = construct(n, f, (F, S, floor))
                longer = ratios(count(graph.order, graph.edges(), 8))
                check(construct(n, f, longer) == graph, "singular reconstruction")
                check(not attainable(n, f, longer[:-1]+(longer[-1]+Q(1, 1000),)),
                      "impossible extension")
    for n, f in ((None, None), (None, Q(1, 4)), (3, None)):
        top, floor = fourth(n, f, 2, 1)
        check(not attainable(n, f, (2, 1, floor)), "strict lower limit")
        check(attainable(n, f, (2, 1, floor+Q(1, 10**30))), "above strict lower limit")
    print(f"Fixed-cycle formula: {checks} checks at and around floors plus higher-order rigidity.")


def random_graphs():
    rng = Random(72617)
    total = 0
    for n in range(2, 9):
        for trial in range(6):
            # Fix the product of clockwise / counterclockwise rates to r**n.
            r = Q(rng.randint(2, 6))
            u = [Q(rng.randint(1, 13), rng.randint(1, 9)) for i in range(n)]
            w = [Q(rng.randint(1, 17), rng.randint(1, 8)) for i in range(n-1)]
            w.append(prod(u)/(prod(w)*r**n))
            edges = list(transitions(u, w))
            more = rng.randint(0, 6)
            for j in range(n, n+more):
                i = rng.randrange(j)
                edges.extend(((i, j, rng.randint(1, 11), 0), (j, i, rng.randint(1, 13), 0)))
            length = 4+trial % 4
            obs = ratios(count(n+more, edges, length))
            f = (r+1)/(n*(r-1))
            m = construct(n, f, obs)
            check((m.u/m.w)**n == prod(u)/prod(w), "same affinity")
            verify_network(m, obs)
            check(attainable(n+1, None, obs), "higher period")
            check(attainable(n, (f+Q(1, n))/2, obs), "stronger affinity")
            check(attainable(None, None, obs), "unrestricted decision")
            total += 1
    print(f"Arbitrary trees: {total} heterogeneous generators, rebuilt at the same affinity and period.")


def period_tests():
    for M in (1, 2, 3, 5, 10, 25, 100, 1000, 10000):
        data = (Q(1, 4), 0, -Q(3, 16)*(1-Q(1, M)))
        check(minimum_period(data) == 4*M+3, "sharp core length")
        f = Q(1, 4*M)
        low, high = Pencil.from_data(None, data).threshold(60)
        check(low < f <= high and not attainable(None, f, data), "sharp affinity infimum")
    data = ("1/4", 0, "-9/50")
    check(fourth(102, None, Q(1, 4), 0)[1] == -Q(56143793, 311995152), "102 floor")
    check(fourth(103, None, Q(1, 4), 0)[1] == -Q(934810337, 5192638704), "103 floor")
    m = construct(103, Q(1001, 103*999), data)
    check(m.order == 309 and m.u/m.w == 1000, "explicit 103-site core")
    c = verify_network(m, data)
    print("All 309 states, generator derivatives:", *c, "minimum ring length", minimum_period(data))
    # The 13-state bare example. On [l,h], K=6r/p-15p^2 at S=0.
    l, h = Q(63115, 100000), Q(63116, 100000)
    def p(t):
        return t*t+(1-t)**2/12

    def q(t):
        return t**3+(1-t)**3/144

    def r(t):
        return t**4+(1-t)**4/1728

    check(3*p(l)**2-2*q(l) < 0 < 3*p(h)**2-2*q(h), "13-state root")
    check(6*r(h)/p(l)-15*p(l)**2 < -Q(3, 16), "13-state lower intercept")
    for a, period in ((201, 853), (202, 606), (210, 281), (225, 189), (250, 146),
                      (300, 121), (400, 108), (500, 105), (651, 104), (652, 103)):
        check(minimum_period(data, affinity=a) == period, "rational affinity bounds")
    rejects(minimum_period, data, 2**30, 200)
    # A closed box of half-width 1/1000 in each population ratio.
    v, h, u = Q(249, 1000), Q(16, 1000), Q(13, 10000)
    check(2-4*h/v-8*u/(3*v*(v-h)) > 0, "increasing in S")
    check(-6*v+3*h+3*h**3/v**2+4*h*u/v**2 < 0, "decreasing in F")
    corner = ("251/1000", "-1/1000", "-179/1000")
    check(minimum_period(corner) == 67, "uniform population lower bound")
    l, h = Pencil.from_data(None, corner).threshold()
    check(Q("128.36532") < 2/h < 2/l < Q("128.36533"), "population affinity")
    print("Period family, ten fixed affinities, deterministic box and 13-state comparison passed.")


def single_gate():
    base = Ring.from_rates([6]*3, [3]*3)
    rho, f, path = search(base, (0, "2/25"))
    check((rho, f, len(path)) == (Q(1, 3), 2, 2), "five-state design")
    verify_path(base, rho, f, (0, "2/25"), path)
    print("Five-state exact witness:", *cumulants(base, path, 4))
    tests = 0
    for ring in (base, Ring.from_rates([7, 6], [3, 5]),
                 Ring.from_rates([9, 8, 2, 3], [2, 7, 1, 4])):
        for length in range(3, 11):
            y = tuple(Q((-1)**j*(j+1), 7) for j in range(3, length+1))
            rate, F, side = search(ring, y)
            verify_path(ring, rate, F, y, side)
            tests += 1
        for s, k in product((-1, 0, 1), repeat=2):
            F = ring.coth+5
            side = synthesize(ring, rho, F, (s, k))
            check(len(side) == 2, "finite uniform guarantee")
            verify_path(ring, rho, F, (s, k), side)
            tests += 1
        # Data on the minimal-rank stratum and the unmodified ring.
        for side in ((), ((Q(1, 2), Q(1)),), ((Q(2), Q(3)), (Q(4), Q(5)))):
            c = count(len(ring.forward)+len(side), transitions(ring.forward, ring.reverse, side), 9)
            values = ratios(c)
            check(synthesize(ring, c[0], values[0], values[1:]) == side, "rank recovery")
    y = tuple(Q((-1)**j*j, 11) for j in range(3, 13))
    rate, F, side = search(base, y)
    verify_path(base, rate, F, y, side)
    print(f"Single gate: {tests} checks, nine exact rank recoveries and one order-12 generator.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="include polynomial identities and regenerate figures")
    args = parser.parse_args()
    moment_problem()
    fixed_boundaries()
    period_tests()
    random_graphs()
    single_gate()
    import budget
    budget.verify()
    for n in (103, 110, 111, 112):
        size, edges = budget.leaf_template(n=n)
        observed = count(size, [(size-1-i, size-1-j, v, mark) for i, j, v, mark in edges])
        expected = target(("1/4", 0, "-9/50"))
        check(observed[0] == 1 and max(abs(a-b) for a, b in zip(observed, expected)) < Q(3, 10**19),
              "rounded leaf design with explicit positive rates")
    print("Four full generators of rounded leaf designs are within 3e-19 per cumulant.")
    import rare
    rare.verify()
    print("Same observed process on two graphs, 12 equal cumulants:", *twins())
    if args.all:
        import algebra
        import figures
        algebra.verify()
        figures.draw()
    print("All requested checks passed.")


if __name__ == "__main__":
    main()
