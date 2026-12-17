"""Reproduce the checks for the three studies. Use --all for the extended replay.

Use --study size, topology or time to run one group. A topic archive
defaults to its own group. The reference calculations use integers, fractions, polynomial identities
and exact real-algebraic signs. Rounded-rate checks have explicit tolerances
and do not enter decisions. Run under Python 3.12 with requirements.txt.
"""

import argparse
from fractions import Fraction as R
from itertools import product
from math import prod
from pathlib import Path
from random import Random
import re
from time import monotonic

import sympy as sp
import z3 as z3

import drive
import balanced
import chain
import case_data
import detection
import concentrate
import calibration
import regularity
import delay
import sampling
import rare
import size_test
import passage
import finite
import gaps
import invisible as inv
import ladder
import pinning
import ports
import rank_law
import rate_examples
import rate_check
import readout
import records
import skellam
import stability
import spine
import robust
import sixth_box
import two
import windows
from studies import TOPICS, selected
from cycle import Pencil, ratios, strict, target
from example import graphs
from generator import count
from realize import check

ROOT = Path(__file__).resolve().parent


def reject(f, *args):
    try:
        f(*args)
    except (TypeError, ValueError):
        return
    raise ArithmeticError(f"Expected rejection by {f.__name__}")


def algebra():
    """Check derivatives, shifts and the two-leaf reduction independently."""
    u, z, f, s, k = sp.symbols("u z f s k")
    c = sp.coth(u)
    kernel = (3 * c**2 - 2) / 12
    second = 6 * kernel + 6 * u * kernel.diff(u) + u**2 * kernel.diff(u, 2)
    S, C = sp.sinh(u), sp.cosh(u)
    rhs = 3 * (u * C - S) ** 2 + S**2 * (S**2 - u**2)
    check(sp.trigsimp(2 * S**4 * second - rhs) == 0, "strict convexity identity")
    y = sp.symbols("y", positive=True)
    approx = ((sp.coth(y) ** 2 / 4 - R(1, 6)) * y**2).series(y, 0, 6).removeO()
    check(sp.expand(approx - (R(1, 4) + y**4 / 60)) == 0, "variance asymptotics")
    c, l = (1 + y * y) / (1 - y * y), (1 - y) / (1 + y)
    check(
        sp.cancel(c * c / 4 - R(1, 6) - 1 / (16 * l * l) + R(1, 24) - l * l / 16) == 0,
        "two levels",
    )
    B = (
        z
        - f * z**2 / 2
        + (3 * f * f - s) * z**3 / 6
        - (15 * f**3 - 10 * f * s + f * k) * z**4 / 24
    )
    a = (c - f) / 2
    b = (1 - s - 6 * f * a) / 6
    d = (c - f * k - (8 * s + 6 * f * f) * a - 36 * f * b) / 24
    expansion = sp.expand(B + c * B**2 / 2 + B**3 / 6 + c * B**4 / 24)
    for j, v in enumerate((1, a, b, d), 1):
        check(sp.cancel(expansion.coeff(z, j) - v) == 0, "inverse coefficient")
    a, p, x, y, v, w = sp.symbols("a p x y v w")
    q = 1 - p

    def response(t, r):
        m3 = t**3 + r * (2 * t + a) + r**2 / (t - a)
        return z - t * z**2 + (t * t + r) * z**3 - m3 * z**4

    d1, d2 = response(x, v), response(y, w)
    t = p * x + q * y
    full = sp.expand(p * d1 + q * d2 + t * d1 * d2)
    r = x * y - p * v - q * w
    height = -r * (x + y) + p * v * (a - y / p + v / (x - a)) + q * w * (a - x / q + w / (y - a))
    for j, val in enumerate((1, 0, -r, -height), 1):
        check(sp.cancel(full.coeff(z, j) - val) == 0, "symmetric identity")
    print("Symbolic moments, variance curvature, Taylor expansion and two-leaf identities")


def polarized_forms():
    """Compare the diagonal and off-diagonal formulas with divided differences."""
    from sixth_order import LEVELS
    from detection import basis, forms
    from sixth_box import control
    from math import gcd

    v = [(R(2), R(3), R(1), R(2)), (R(0), R(1), R(4), R(7)), (R(5), R(1), R(6), R(0))]
    p = [inv.C, R(1), R(7, 5), R(1, 5), R(3, 7), R(2, 9), R(13, 19)]
    for level in LEVELS:
        pts = basis(level)
        h = len(pts)
        coef = (
            v
            if level == 3
            else [
                [
                    sum(p[j - i] * x[i] for i in range(min(3, j) + 1))
                    - (level * R(7, 24) * x[j] if j < 4 else 0)
                    for j in range(7)
                ]
                for x in v
            ]
        )
        rule = forms(v, level, p)
        for m in (2, 3):
            w = [(-m) ** (h - i) + i for i in range(h)]
            matrix = sp.Matrix(coef) * sp.Matrix(control(pts, w, h)) * sp.Matrix(coef).T
            vals = [R(t) for t in matrix]
            den = sp.ilcm(*(a.denominator for a in vals))
            integers = [int(den * t) for t in vals]
            factor = gcd(*integers)
            direct = [j for row in rule(w) for j in row]
            check([i // factor for i in integers] == direct, "polar forms agree")
    print("Independent monomial and evaluation kernels at all 14 levels")


def bracketing():
    for q in (R(1, 2), R(13, 37), R(1, 2**3400), 1 - R(1, 10**30)):
        for n in (2, 513, 701):
            lo, hi = drive.root_interval(q, n, 72)
            check(0 <= lo <= hi <= 1 and lo**n <= q <= hi**n, "radical enclosure")
    for q in (R(1, 49), R(1, 9), R(1, 2)):
        lo, hi = drive.log_range(q)
        a, b = drive.log_range(q, 36)
        check(lo <= a < b <= hi and b - a < R(1, 10**32), "log enclosure")
    for q in (0, 1, -2, 0.5):
        reject(drive.bias, q)
    reject(finite.minimum, R(1, 2), R(1, 2))
    reject(finite.minimum, R(1, 2), (-1,))
    reject(drive.works, 1, R(1, 4), (1,))
    reject(ladder.data, ".19")
    reject(ports.count, [(1, 1, 2, 1)])
    reject(ports.count, [(1, 1, 1, 1), (2, 1, 2, 4)])
    check(finite.minimum("1/9", ("1/100",)) is None, "unrestricted length fails")
    check(finite.minimum("1/9", (1, "1/4", "1/4")).lower == 2, "uniform equality")
    for n in (2, 3, 5, 8):
        q = R(1, 3) ** n
        f = R(2, n)
        for L in (2, 3, 6, 7):
            mu = (R(1),) + (R(0),) * (L - 1)
            obs = drive.observations(n, f, mu)
            check(
                drive.shortest(q, obs) == n and finite.analytic(q, obs).lower == n,
                "uniform period",
            )
            for j in (1, 2):
                if 2 * j + 2 > L:
                    continue
                mu = tuple(sum(R(k**i, j + 1) for k in range(j + 1)) for i in range(L))
                obs = drive.observations(n, f, mu)
                p = Pencil.from_data(n, obs)
                check(
                    drive._algebraic_feasible(p, R(1, 3) ** n, n) and drive.works(n, q, obs),
                    "flat rank",
                )
                check(drive.small_plan(n, f, obs).size == n * (j + 1), "singular length")
                if L > 2 * j + 2:
                    bad = drive.observations(n, f, (*mu[:-1], mu[-1] + 1))
                    check(
                        not drive._algebraic_feasible(Pencil.from_data(n, bad), R(1, 3) ** n, n)
                        and not drive.works(n, q, bad),
                        "late inconsistency",
                    )
    print("Radical and logarithm bounds, rank drops, singular replay and malformed inputs")


def ladder_checks():
    q0 = R(1, 9)
    for q, v in (
        ("1/10", 4),
        ("11/100", 5),
        (q0, 7),
        (".1118", 13),
        (".112", None),
        (q0 - R(1, 10**70), 5),
        (q0 + R(1, 10**70), 7),
    ):
        step = ladder.staircase(q)
        check((step.fourth if step else None) == v, "staircase")
        for data in (ladder.data()[:2], ladder.data()):
            b = finite.minimum(q, data)
            check((b.lower if b else None) == (v - 1 if v and len(data) == 2 else v), "drive test")
            check(drive.shortest(q, data) == (step.ring if step else None), "moment minimum")
    check(ladder.boundary(2) == (q0, q0), "algebraic threshold")
    expected = [
        101020514433,
        111111111111,
        111674809189,
        111771748817,
        111798485894,
        111808134988,
        111812282500,
        111815987625,
        111817087843,
        111817161184,
    ]
    for j, y in zip((1, 2, 3, 4, 5, 6, 7, 10, 20, 100), expected, strict=True):
        lo, hi = ladder.boundary(j, bits=130)
        check(y <= lo * 10**12 <= hi * 10**12 < y + 1, "printed threshold")
    for v in ("1/5", ladder.DEFAULT, "1/4"):
        for n in (2, 3, 5, 12, 513, 10**9):
            q = ladder.example(n, v)
            check(
                ladder.staircase(q, v) == ladder.Step(n, n, 2 * n, 2 * n + 1), "plateau interior"
            )
    for n, f in enumerate(
        map(R, ("85/86", "1517/1593", "101/108", "53909/58135", "111023/120294")), 2
    ):
        q = drive.from_f(n, f)
        step = ladder.staircase(q)
        check(step.ring == n and step.fourth == 2 * n + 1, "rational step")
        for L in (3, 4):
            obs = ladder.data()[: L - 1]
            graph = drive.small_plan(n, f, obs)
            check(
                graph.size == 2 * n + L - 3 and skellam.direct(graph, L) == target(obs),
                "step generator",
            )
    print("Drive thresholds through a billion sites, exact generators on ten plateaus/prefixes")


def physical_plan(n, trial, L):
    """Start with a unit-current graph, derive observations from its generator."""
    m = sum(range(1, n + 1))
    p = tuple(R(j, m) for j in range(1, n + 1))
    u = tuple(R(j, j + 2 + trial) for j in range(1, n + 1))
    side = []
    for j in range(n):
        k = (j + trial) % 3
        branch = tuple((R(1 + i + trial, 4), R(j + i + 2)) for i in range(k))
        # Compute the equilibrium mass of the root directly on the path.
        total = ratio = R(1)
        for a, b in branch:
            ratio *= a / b
            total += ratio
        side.append((1 / total, branch))
    base = skellam.FluxPlan(u, p, tuple(side))
    return prod(u), ratios(skellam.direct(base, L))


def replay_plans(extended):
    tests = 0
    for n, L in product((2, 3, 4, 6), range(2, 9 if extended else 7)):
        f = R(2, n)
        mu = tuple(sum(R(j**i, 6) for j in range(6)) for i in range(L))
        obs = drive.observations(n, f, mu)
        q = drive.from_f(n, f)
        graph = drive.small_plan(n, f, obs)
        check(drive.inverse_moments(n, f, obs) == mu and drive.works(n, q, obs), "moment inverse")
        check(graph.size == (n + 1 if L == 2 else drive.worst(n, L)), "top correction")
        check(
            skellam.direct(graph, L) == target(obs) and skellam.ring_bias(graph) == q, "full graph"
        )
        tests += 1
    for n, j in product((2, 3, 4, 6), range(3)):
        q, data = physical_plan(n, j, 7)
        check(drive.works(n, q, data), "heterogeneous graph feasible")
        check(drive.shortest(q, data) <= n, "period upper bound")
        check(
            drive._algebraic_feasible(Pencil.from_data(n, data), q, n),
            "real algebraic block check",
        )
    print(tests, "uniform constructions and 12 nonuniform generator tests")


def separated():
    """The shortest ring need not minimize total size."""
    path = ((R(1), R(1)), (R(2), R(2)))
    p = tuple(R(2 * i - 1, 36) for i in range(1, 7))
    model = skellam.FluxPlan((R(1, 3),) * 6, p, ((R(1, 3), path),) + ((R(1), ()),) * 5)
    obs = ratios(skellam.direct(model, 11))
    q = skellam.ring_bias(model)
    check(q == R(1, 729) and drive.shortest(q, obs) == 5, "shortest five")
    H, D = gaps.recover(6, 2, q, obs)
    check(H.degree() == 8 and D == gaps.poly(1 + 5 * gaps.z / 2 + gaps.z**2 / 2), "degree eight")
    check(gaps.decide(6, 2, q, obs, True) and not gaps.decide(5, 3, q, obs), "different lengths")
    m = finite.minimum(q, obs, 0)
    check(m.period == 5 and m.exact and m.upper == 8, "shortest not optimal")
    print("Exact rational separation. Minimum period 5, minimizing period 6, total 8")


def one_leaf_check(a, b, d, l):
    """A separate real feasibility test with three unknowns eliminated."""
    if b == 0 or -d / b <= 0:
        return False
    x = -d / b
    y, h, p = z3.Reals("leaf_y leaf_h leaf_p")
    z = z3.SolverFor("QF_NRA")
    z.add(
        y > 0, h > 0, p > 0, p < 1, y <= l * (1 - p), h < p * x, p * y - h == a, h * (x - y) == b
    )
    z.set(timeout=2000)
    ans = z.check()
    check(ans != z3.unknown, "leaf system")
    return ans == z3.sat


def binary(extended):
    rng = Random(281232)
    q0 = R(1, 9)
    l = R(1, 2)
    eps = R(1, 10**70)
    for shift, ans in ((-eps, 4), (0, 5), (eps, 4)):
        check(two.cost(q0 + shift, (R(5, 4), 1, 1)) == ans, "isolated match")
    # Interior tangency, nonattained height, allowed moment floor.
    x = R(1, 2)
    a, b = R(-3, 32), R(9, 128)
    for k in (-1, 0, 1):
        t = b + k * eps
        check(two.one_leaf(a, t, -x * t, two.ell(q0)) == (k <= 0), "cubic contact")
    a, r = R(-1, 8), R(1, 256)
    b = a * a - r
    for h, ans in ((two.symmetric(a, r, R(1, 8)), 4), (-R(1, 2048), 5), (R(0), 5)):
        d = 3 * a * b - 2 * a**3 - h
        check(two.cost(q0, two.data_from(q0, a, b, d)) == ans, "allowed endpoints")
        if h < 0:
            above = two.cost(q0, two.data_from(q0, a, b, d + eps))
            check(above == (4 if ans == 5 else None), "strict height")
    # Sign change at the single-attachment boundary from both sides.
    for a in (-R(1, 8), R(0), R(1, 32)):
        b = a * a if a <= 0 else -R(1, 128)
        for val in (-eps, 0, eps):
            data = two.data_from(q0, a, b + val, 0)
            check(two.cost(q0, data[:2]) == (3 if val > 0 else 4), "two gates")
    feasible = 0
    total = 240 if extended else 36
    for i in range(total):
        q = (q0, R(1, 4), R(1, 7), R(23, 29))[i % 4]
        a, b, d = (
            R(rng.randrange(-64, 12), 80),
            R(rng.randrange(-64, 256), 240),
            R(rng.randrange(-256, 32), 200),
        )
        data = two.data_from(q, a, b, d)
        check(two.coefficients(q, data) == (a, b, d), "coefficient roundtrip")
        for j in range(1, 4):
            ok = two.cost(q, data[:j]) is not None
            check(ok == drive.works(2, q, data[:j]), "two-site moment test")
            feasible += ok
    for _ in range(30 if extended else 8):
        p = R(rng.randrange(1, 30), 32)
        x = R(rng.randrange(1, 35), 32)
        y = l * (1 - p) * R(rng.randrange(1, 20), 20)
        h = p * x * R(rng.randrange(1, 10), 10)
        a = p * y - h
        b = h * (x - y)
        for t in (b, -b, R(rng.randrange(-16, 17), 100)):
            if t:
                check(
                    two.one_leaf(a, t, -x * t, two.ell(q0)) == one_leaf_check(a, t, -x * t, l),
                    "leaf replay",
                )
    print(
        3 * total,
        "two-site moment comparisons,",
        feasible,
        "feasible. Cubic tests and boundaries passed",
    )


def finite_system():
    """Substitute a positive star directly and replay an SMT-LIB export."""
    for n, L, config in (
        (2, 4, ((1, 0), (0, 1))),
        (3, 7, ((2, 0), (0, 0), (1, 1))),
        (4, 6, ((0, 0), (1, 2), (0, 0), (2, 1))),
    ):
        # Each pair gives the number of leaves and a spacing offset.
        p = tuple(R(2 * i + 1, n * n) for i in range(n))
        u = tuple(R(j + 1, j + 4) for j in range(n))
        q = prod(u)
        rows = []
        edges = []
        count_off = sum(k for k, _ in config)
        tmp = n
        root = []
        for i, (k, t) in enumerate(config):
            row = [(p[i] / (k + 2), R(t + 2 * k - j, 7 + i)) for j in range(k)]
            rows.append(row)
            d = p[i] - sum(a for a, _ in row)
            root.append(d)
            for a, x in row:
                edges.extend([(i, tmp, a / (d * x), 0), (tmp, i, 1 / x, 0)])
                tmp += 1
        for i, r in enumerate(u):
            j = (i + 1) % n
            edges.extend(
                [
                    (i, j, 1 / ((1 - r) * root[i]), int(j == 0)),
                    (j, i, r / ((1 - r) * root[j]), -int(j == 0)),
                ]
            )
        obs = ratios(count(tmp, edges, L))
        clauses, (mass, qv, v) = finite.system(n, count_off, q, obs)
        eq = []
        for i in range(n):
            eq.extend((mass[i] == p[i], qv[i] == u[i]))
            for j, (a, x) in enumerate(v[i]):
                s, t = rows[i][j] if j < len(rows[i]) else (0, 0)
                eq.extend((a == s, x == t))
        solver = z3.SolverFor("QF_NRA")
        solver.add(*clauses, *eq)
        check(solver.check() == z3.sat, "substitution")
        clone = z3.SolverFor("QF_NRA")
        clone.from_string(solver.to_smt2())
        check(clone.check() == z3.sat, "SMT-LIB")
        clone.add(mass[0] != p[0])
        check(clone.check() == z3.unsat, "contradiction")
        check(gaps.decide(n, count_off, q, obs) is not False, "spectrum filter")
    check(finite.terminal(2, 2, R(1, 9), (1, 1), 0) is None, "expired budget")
    check(finite.solver(2, 0, R(1, 9), (1,)).check() == z3.sat, "uniform pair")
    check(finite.solver(2, 0, R(1, 9), (R(5, 4),)).check() == z3.unsat, "pair at noise ceiling")
    print("Transfer equations, SMT-LIB, bare exclusions, and timeout semantics")


def windows_check(extended):
    examples = [(2, 1, 1), (3, 2, 1)]
    if extended:
        examples += [(7, 3, None), (4, 4, None), (2, 5, 5)]
    table = [
        (4, ".99", ".997"),
        (15, ".49", ".99992"),
        (16, ".27", ".99976"),
        (16, ".16", ".99963"),
        (25, ".09", ".9999994"),
    ]
    for idx, (n, m, f) in enumerate(examples):
        a, b, c = windows.sharp_pair(n, m, f)
        j, mass, ratio = table[idx]
        check(
            c.width == R(1, 2**j) and min(c.masses) > R(mass) and c.lhs < R(ratio) * c.rhs,
            "printed certificate",
        )
        f = R(2, n) if f is None else R(f)
        check(c.proves and drive.shortest(c.q, b) == drive.shortest(c.q, a) == n, "sharp drive")
        check(
            a == b[:-1] and windows.certify(c.q, n, m, drive.spectral(a), c.scale, c.width) == c,
            "prefix",
        )
        for data in [a, b]:
            graph = drive.small_plan(n, f, data)
            L = len(data) + 1
            check(graph.size == drive.worst(n, L), "sharp cost")
            if n <= 3 and m <= 2:
                check(skellam.direct(graph, L) == target(data), "sharp example rates")
        if m == 1:
            check(finite.analytic(c.q, a).lower == 2 * n, "tail bound")
    other = windows.sharp_pair(4, 1)[0]
    ans = finite.analytic(drive.from_f(4, R(1, 2)), other)
    check(ans.exact and ans.lower == 8 and ans.reason == "right-tail variance", "tail corollary")
    print(len(examples), "pairs of disjoint-window certificates and a third-order tail test")


def rank_check(extended):
    q = R(1, 9)
    cases = 0
    for L in range(2, 10 if extended else 7):
        for points in ((0,), (1,), (0, 2), (1, 3), (0, 1, 2, 3, 4), (1, 2, 3, 4, 5)):
            if not extended and L > 4 and len(points) > 1 and points[0] > 0:
                continue
            mu = tuple(sum(R(t**j, len(points)) for t in points) for j in range(L))
            data = drive.observations(1, R(5, 4), mu)
            result = rank_law.certify(q, data)
            rank = min(len(points), (L + 1) // 2)
            check(result.rule.rank == rank and result.size == L + 2 - rank, "rank")
            check(
                rank_law.minimum(q, data) == result.size == finite.analytic(q, data).lower,
                "minimum",
            )
            check(prod(result.flux) == q and drive.shortest(q, data) == 2, "period two")
            exact = target(data)
            approx = count(result.size, result.midpoint(), L)
            check(
                max(abs(a - b) for a, b in zip(exact, approx, strict=True)) < R(1, 10**19),
                "midpoint",
            )
            if strict(mu):
                plan = skellam.single_plan(q, data)
                check(plan.size == result.size and skellam.direct(plan, L) == exact, "strict rule")
            cases += 1
    for row in ((1, 0, 1), (1, 1, 0), (1, 2, 4, 9), (1, 2, 3, 4), (1, 2, 4, 8, 17), (1, -1, 1)):
        check(rank_law.represent(row) is None, "no positive measure")
    print(cases, "interpolation certificates and independent midpoint replays")


def shifted(extended):
    q0 = R(1, 9)
    checks = 0
    weak = (R(1, 3) + R(1, 10**10)) ** 2
    for t in (R(0), R(1, 4)) if extended else (R(0),):
        for L in range(3, 9):
            data = two.poisson(q0, L, t)
            for q, required in ((R(1, 16), L // 2 + 2), (q0, L + 1), (weak, 2 * ((L + 1) // 2))):
                check(skellam.minimum(q0, q, L, t) == required, "three costs")
                plan = skellam.witness(q0, q, L, t)
                check(skellam.ring_bias(plan) == q and plan.size == required, "witness cost")
                diff = [
                    abs(a - b) for a, b in zip(skellam.direct(plan, L), target(data), strict=True)
                ]
                if L % 2 == 0 and q == weak:
                    check(not any(diff[:-1]) and diff[-1] < R(1, 10**34), "rounded weak example")
                else:
                    check(not any(diff), "exact shifted example")
                if q == q0:
                    v, w = (len(path) for delta, path in plan.rules)
                    check(abs(v - w) <= 1 and two.renewal_match(q, data) == required, "balanced")
                checks += 1
    print(checks, "shifted Poisson-difference graph replays across three drives")


def table():
    """Use the printed rational rates as a separate input."""
    src = (ROOT / "paper/invisible.tex").read_text(encoding="utf-8")
    block = src.split(r"\label{rates}", 1)[1].split(r"\end{table}", 1)[0]
    rows = re.findall(r"& (\d\d) & \$(\d+/\d+)\$ & \$(\d+/\d+)\$", block)
    check(len(rows) == 13, "rate table length")
    for f, portion in ((records.six, rows[1:7]), (records.seven, rows[7:])):
        rates = {}
        for pair, a, b in [rows[0], *portion]:
            i, j = map(int, pair)
            rates[i, j] = (R(a), int(pair == "01"))
            rates[j, i] = (R(b), -int(pair == "01"))
        check(rates == {(i, j): (v, k) for i, j, v, k in f()}, "rate table")
        n = 1 + max(max(idx) for idx in rates)
        channels = [(i, j, v, k) for (i, j), (v, k) in rates.items()]
        check(count(n, channels, 20) == target(inv.list_at(1, 20)), "20 from printed table")
    print("All entries in the rate table and both tilted generators through order 20")


def identities():
    t = sp.Symbol("t")
    lhs = (inv.U(t) ** 2 * inv.V(t) - 2 * inv.U(t) - inv.V(t)) / 2
    check(sp.cancel(lhs - inv.curve(t)) == 0, "three-site formula")
    rhs = (
        (t + 2) ** 2
        * (2 * t - 1) ** 2
        * (703 * t * t - 2109 * t - 868)
        / (9 * t * (2329 * t * t - 220))
    )
    check(sp.cancel(lhs - 1 - rhs) == sp.cancel(lhs + inv.curve(-t)) == 0, "two spectral edges")
    check(
        sp.cancel(inv.curve(4 + inv.SCALE * inv.z)).subs(inv.z, 0) == sp.Rational(25, 7),
        "zero field",
    )
    w = sp.Matrix([266, 74, 147])
    U, V = inv.U(R(4)), inv.V(R(4))
    G = sp.Matrix([[U, -7, -1], [-sp.Rational(1, 7), U, -1], [-1, -1, V]])
    check(G * w == sp.zeros(3, 1), "positive null vector")
    check(
        inv.curve(R(4)) == R(25, 7)
        and sp.diff(lhs, t).subs(t, 4) * inv.SCALE == sp.Rational(24, 7),
        "unit-current normalization",
    )


def paired(extended):
    identities()
    table()
    for d in range(1, 4 if extended else 3):
        L = 13 * d - 4
        obs = inv.list_at(d, L)
        check(
            obs[0]
            == R(24683096101009, 40989130701144)
            + R(2, d) * sum(R(1, 100 * i) for i in range(1, d))
            < R(2, 3),
            "two sites excluded",
        )
        check(drive.shortest(inv.Q, obs[:3]) == 3, "period")
        H, D, g = inv.marked_determinant(d)
        check((H.degree(), D.degree(), g.degree()) == (7 * d, 7 * d - 3, d), "cancellations")
        solution = pinning.recognize(inv.Q, obs, 3)
        check(
            solution
            and (solution.total, solution.edges, solution.triples) == (7 * d, 4 * d, d - 1),
            "double-edge recognition",
        )
        check(
            solution.first[1].degree() == 2 * d - 1 and solution.last[1].degree() == 3 * d - 1,
            "minimum responses",
        )
        if d <= 2:
            check(inv.replay(d, L) == target(obs), "generator recurrence")
        rates, _, X = records.verify(d, full=d <= 2)
        K = readout.sample(*records.decorate(d, records.six))
        check(K == readout.sample(*records.decorate(d, records.seven)), "marked law")
        check((X * sp.diag(*rates) - K).applyfunc(sp.cancel) == sp.zeros(2), "silent inverse")
        check(K.subs(inv.z, 0) * sp.ones(2, 1) == sp.ones(2, 1), "waiting probability")
        sizes = readout.sizes(K)
        check((sizes.general, sizes.ring) == (6 * d, 7 * d), "two minimum dimensions")
        print(
            "d =",
            d,
            "common record, minimum sizes",
            sizes.general,
            sizes.ring,
            "canceled degree",
            g.degree(),
        )
    perm = [1, 2, 0, 3]
    obs = [readout.sample(4, [(perm[i], perm[j], v, m) for i, j, v, m in e]) for e in graphs()]
    check(
        obs[0] == obs[1] and readout.sizes(obs[0]).general == readout.sizes(obs[0]).ring == 4,
        "four-state controls",
    )
    cert = stability.certify()
    check(
        max(cert.rouche) < R(9, 10)
        and max(cert.errors) < R(47, 200)
        and stability.upper(cert.pole) < R(4, 25),
        "stability thresholds",
    )
    print("Exclusion box verified for all eight ratios and Q with radius", cert.radius)


def triangles(extended):
    for v in range(3, 14 if extended else 9):
        rows = ports.sharp(v)
        costs = ports.count(rows)
        left, right = [ports.build(rows, h, balance=(3, 5)) for h in (False, True)]
        check(ports.extract(*left) == ports.extract(*right), "terminal returns")
        shape = readout.sizes(readout.sample(*left))
        check(
            shape.general == costs.general == v and shape.ring == costs.ring == v + (v - 3) // 2,
            "sharp triangle overhead",
        )
    for n in range(3, 7):
        small, big = chain.pair(n, 7)
        K = readout.sample(*small)
        check(K == readout.sample(*big), "same marked record on extension")
        for input_data in (K, K[::-1, ::-1]):
            dims, value = chain.peel(input_data)
            check(
                dims.period == n and dims.linear == small[0] and value == big[0] <= dims.cap,
                "forced peeling",
            )
    print("Sharp triangle examples, nonuniform balance, and both orders of terminal removal")


def spectra():
    for n, k in product(range(2, 7), range(3)):
        q = R(1, 4) ** n
        sites = tuple(R(j + 1, n * (n + 1) // 2) for j in range(n))
        sides = (tuple((R(i + 1, 2), R(i + 1)) for i in range(k)),) + ((),) * (n - 1)
        rules = []
        for side in sides:
            w = R(1)
            mass = w
            for a, b in side:
                w *= a / b
                mass += w
            rules.append((1 / mass, side))
        graph = skellam.FluxPlan((R(1, 4),) * n, sites, tuple(rules))
        L = n + 2 * k
        data = ratios(skellam.direct(graph, L))
        check(gaps.decide(n, k, q, data, True), "one-site inverse")
        check(finite.terminal(n, k, q, data), "recovered rational discriminant")
    print("15 full graphs with a bare ring or a single attachment site")


def adversarial_checks(extended):
    """Tie the two independent replays to the exact public instruments."""
    import sampling_replay as alt
    import stationary_replay

    alt.certify()
    gs = alt.read_rows("observation-pairs.csv")

    def channels(g):
        return {(i, j, s): v for i, j, v, s in g[1]}

    def check_failure(g):
        try:
            alt.check_triangle(g, 10**12)
        except ArithmeticError:
            return
        raise ArithmeticError("A modified observation table was accepted")

    bad = dict(gs["A7"])
    bad[2, 0, 0] = bad.pop((2, 0, 1))
    check_failure(bad)
    bad = dict(gs["A7"])
    bad[2, 6, 0] += R(1, 10**100)
    check_failure(bad)

    for T in (10**8, 10**10, 10**12, 10**17) if extended else (10**17,):
        models = sampling.examples(T)
        a, x = alt.retime(gs["A7"], T)
        b, _ = alt.retime(gs["B7"], T, x)
        check(
            a == channels(models["A7"]) and b == channels(models["B7"]), "independent moment fit"
        )
        shift = R(29, T)
        u = calibration.baseline(shift)
        v, _ = calibration.add_leaf(u, T)
        check(
            alt.calibrated(T, shift) == (channels(u.graph), channels(v.graph)),
            "affine determinant fit",
        )
        plan = size_test.plan(T, True)
        check(
            alt.block_check(T) == (plan.cutoff, plan.block, plan.duration), "integer block design"
        )
        g, h = models["A6"], models["A7"]
        bound = sampling.entropy((g[0], iter(g[1])), (h[0], iter(h[1])))
        check(bound == sampling.entropy(g, h), "one-shot iterables for the path bound")
        w = passage.lifted((g[0], iter(g[1])), 4)
        check(w == alt.series(channels(g))[1], "one-shot iterable in the lifted chain")
    reject(passage.estimate, [], 0, [1], (0, 1))
    reject(passage.estimate, [], 10, [1], (1, 1))
    reject(sampling.entropy, models["A7"], models["A6"])
    stationary_replay.identities()
    stationary_replay.control()
    if extended:
        stationary_replay.certify()
    print("Independent comparisons and rejection tests passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="longer tests and figure rebuild")
    parser.add_argument("--study", choices=TOPICS, help="limit checks and figures to one topic")
    args = parser.parse_args()
    study = selected(args.study)
    start = monotonic()
    if study in (None, "size"):
        algebra()
        bracketing()
        ladder_checks()
        replay_plans(args.all)
        binary(args.all)
        finite_system()
        spectra()
        separated()
        windows_check(args.all)
        shifted(args.all)
        rank_check(args.all)
        rate_check.audit(args.all)
        delay.audit()
        concentrate.audit(args.all)
    if study in (None, "topology"):
        polarized_forms()
        triangles(args.all)
        spine.audit(args.all)
        case_data.audit()
        rate_examples.audit()
        paired(args.all)
        detection.short_tests()
        balanced.replay()
        robust.arbitrary()
        robust.free_drive()
        sixth_box.certify()
        print("Perturbation boxes through orders 6, 9, 10, 12 verified")
    if study in (None, "time"):
        sampling.audit(args.all)
        passage.audit(args.all)
        size_test.audit()
        rare.audit(args.all)
        calibration.audit()
        regularity.identities()
        regularity.certify()
        adversarial_checks(args.all)
    if args.all:
        from draw import draw

        total = draw(study)
        print(total, "vector figures rebuilt")
    print("All requested checks passed in", round(monotonic() - start, 1), "seconds")


if __name__ == "__main__":
    main()
