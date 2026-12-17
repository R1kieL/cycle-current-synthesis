"""Cross-check strict boundaries, variable multiplicities and both spectral levels.

Run directly with Python 3.12, or as part of python -B verify.py --all.
All comparisons use rational arithmetic, including the complete generators.
"""

from collections import Counter
from fractions import Fraction as Q
from math import prod
from random import Random

import sympy as sp

import counts
import profiles
from budget import Box
from cycle import attainable, ratios, target
from generator import count
from realize import check
from short_ring import rounded_example, threshold
from threshold import endpoint, reciprocal_cost


def obs(f, q, r):
    s = 3 * f * f - 2 * q
    return f, s, 6 * r / f - 15 * f * f + 10 * s


def profile_sides():
    """Use the separate cubic bound to predict the sign at fixed n and g.

    The profile has height n on [0,a] and g on [b,c]. The integral
    of (x-a)(x-b)(x-c) from a to c is nonnegative, including equality
    at step zero. A non-step spectral density pays strictly more.
    Above the boundary, the three-endpoint profile suffices.
    """
    cases = 0
    for n in range(2, 14):
        for g in range(1, n + 1):
            for step in (0, 1):
                a = Q(1, n + g)
                b = (2 + step) * a
                c = (3 + step) * a
                f, q, r = tuple(n * a**j + g * (c**j - b**j) for j in (2, 3, 4))
                # width = a. step zero is exact equality of both gaps, excluded by finite rates
                for side in (-1, 0, 1):
                    d = (f, q, r + side * Q(1, 10**36))
                    ans = profiles.classify(d, n, g)
                    check(bool(ans) == (side > 0), (n, g, step, side, ans))
                    exact = obs(*d)
                    check(
                        counts.fixed_gate(exact, n, g) == (side > 0),
                        (n, g, step, side, ans, exact),
                    )
                    if g == n:
                        check(attainable(n, None, exact) == (side > 0), "all sites")
                    cases += 1
    check(cases == 540, "boundary coverage")
    print("Boundary cases passed", cases)


def arbitrary():
    """Independently generate the data, including repeated leaf poles."""
    rng = Random(171268)
    cnt = Counter()
    for n in range(2, 11):
        for j in range(28):
            base = 10 ** (j % 7 + 1)
            g = rng.randrange(n + 1)
            pos = rng.sample(range(n), g)
            mu = [Q(rng.randint(1, 50), rng.randint(1, 60)) for i in range(n)]
            w = [Q(rng.randint(1, 50), rng.randint(1, 60)) for i in range(n)]
            # Deliberately highly inhomogeneous cycle times. Fix the exact bias even near equilibrium.
            bias = [Q(1) + Q(1, base), Q(base) ** n, Q(3, 2), Q(5) ** n][j % 4]
            mu[0] *= prod(w) * bias / prod(mu)
            edges = []
            S = n
            for i in range(n):
                z = (i + 1) % n
                edges.extend([(i, z, mu[i], int(z == 0)), (z, i, w[i], -int(z == 0))])
            for i in pos:
                parents = [i]
                for _ in range(1 + (j + 2 * i) % 4):
                    up = rng.choice(parents)
                    a = Q(rng.randrange(1, 11), rng.randrange(1, 12))
                    b = Q(1, base) if j % 3 == 0 else Q(rng.randrange(1, 11), rng.randrange(1, 12))
                    edges.extend([(up, S, a, 0), (S, up, b, 0)])
                    parents.append(S)
                    S += 1
            val = ratios(count(S, [(S - i - 1, S - k - 1, a, j) for i, k, a, j in edges], 4))
            pp = counts.inverse_powers(val)[1:]
            ans = profiles.classify(pp, n, max(g, 1))
            check(ans, (n, g, val))
            check(counts.fixed_gate(val, n, max(g, 1)), "principal test")
            if g == 0:
                check(not counts.bare_obstruction(val, n), "bare test")
            if S > n:
                check(not counts.upper_tail_obstruction(val, S - n), "tail test")
            cnt[ans[0]] += 1
    check(cnt.total() == 252, "graph coverage")
    print("Additional full generators passed", cnt.total(), dict(cnt))


def profile_derivatives():
    """Differentiate the three constraints, then the Lagrange velocity field."""
    a, b, c, x, g, v, w = sp.symbols("a b c x g v w")
    nodes = [a, b, c]
    moments = sp.Matrix([x**j + g * (a**j - b**j + c**j) for j in (1, 2, 3)])
    vel = (-moments.jacobian(nodes).inv() * moments.diff(x)).applyfunc(sp.factor)

    def derivative(expr):
        return sp.factor(
            expr.diff(x) + sum(expr.diff(z) * u for z, u in zip(nodes, vel, strict=True))
        )

    grad = derivative(x**4 + g * (a**4 - b**4 + c**4))
    check(sp.expand(grad - 4 * (x - a) * (x - b) * (x - c)) == 0, "fourth-power derivative")
    check(
        sp.factor(derivative(grad).subs(x, b) - 4 * (b - a) * (b - c) * (1 - 1 / g)) == 0,
        "middle curvature",
    )
    check(
        sp.factor(derivative(vel[0]).subs({a: 0, x: b}) - (c - b) * (1 - 1 / g) / (g * b * c))
        == 0,
        "opening",
    )
    # At two copies of c the diagonal and mixed entries determine the
    # symmetric Hessian for any multiplicity.
    velocities = [(v + w) * u.subs(x, c) for u in vel]
    acc = sum(
        weight
        * (
            speed * vel[0].diff(x)
            + sum(u * vel[0].diff(y) for u, y in zip(velocities, nodes, strict=True))
        )
        for weight, speed in [(v, v), (w, w)]
    )
    check(
        sp.factor(
            acc.subs({a: 0, x: c}) + (c - b) * (v * v + w * w + (v + w) ** 2 / g) / (g * b * c)
        )
        == 0,
        "closing",
    )
    groups = [(3, Q(1, 9)), (2, Q(1, 11))]
    check(
        counts.residual((1, 0, 1), 2, groups) == counts.residual((1, 0, 1), 2, iter(groups)),
        "iterator",
    )
    print("First and second variations of the profile constraints passed.")


def quartic(m, r):
    return (
        (m - 2) * (m - 1) ** 2 * (m + 1) * r**4
        + 6 * (m - 2) * (m**2 - 1) * r**3
        + 6 * (2 * m * m - 5) * r * r
        + 36 * r
        - 18
    )


def positions(m, r):
    w = (m - 1) * r + 2
    return (
        r * (m - 1) * ((m - 2) * r + 3) / (3 * w),
        ((m * m - 1) * r**2 + 3 * m * r + 3) / (3 * w),
    )


def concavity():
    """Verify the quartic reduction and both envelope derivatives."""
    m, r, d, z, x = sp.symbols("m r d z x")
    pol = sp.Poly(quartic(m, r), r, domain=sp.QQ.frac_field(m))
    zz, dd = positions(m, r)
    for j in (1, 2, 3):
        num = sp.cancel(1 + m * r**j + (-zz) ** j - 2 * dd**j).as_numer_denom()[0]
        check(sp.Poly(num, r, domain=pol.domain).rem(pol).is_zero, "quartic substitution")
    check(sp.factor(dd - zz - r - (1 - r) / ((m - 1) * r + 2)) == 0, "position order")
    J = d * z + (d - z) * r / 2 - r**2 / 3
    dr = -r * J / (m * (r + z) * (d - r))
    dz = r**2 * (d - r / 3) / (2 * (r + z) * (d + z))
    dd = -(r**2) * (z + r / 3) / (4 * (d - r) * (d + z))

    def diff(expr):
        return expr.diff(m) + expr.diff(r) * dr + expr.diff(d) * dd + expr.diff(z) * dz

    for j in (1, 2, 3):
        check(sp.factor(diff(1 + m * r**j + (-z) ** j - 2 * d**j)) == 0, "linearized constraint")
    D = 1 + m * r**4 + z**4 - 2 * d**4
    Dp = 4 * sp.integrate((x - r) * (x + z) * (x - d), (x, 0, r))
    Dpp = 4 * (
        -m * (r + z) * (d - r) * dr**2 + (r + z) * (d + z) * dz**2 - 2 * (d - r) * (d + z) * dd**2
    )
    check(sp.factor(diff(D) - Dp) == 0 and sp.factor(diff(Dp) - Dpp) == 0, "derivatives")
    check(
        sp.expand(J - (d - r / 3) * (z + r / 4) - r * (3 * d - 2 * z - 3 * r) / 12) == 0,
        "strict curvature",
    )
    check(
        all(v > 0 for v in sp.Poly((4 * (m + 3) - 1) ** 2 - 36 * (m + 3), m).all_coeffs()),
        "last comparison",
    )
    for n in (3, 4, 5, 7, 11, 15000, 10**8):
        lo, hi = Q(0), Q(1, 2)
        for _ in range(330):
            mid = (lo + hi) / 2
            if quartic(n, mid) < 0:
                lo = mid
            else:
                hi = mid
        r0 = Box(lo, hi)
        z0, d0 = positions(n, r0)
        coefficient = 6 * (1 + n * r0**4 + z0**4 - 2 * d0**4)
        ref = endpoint(n, bits=330)
        check(max(ref.lo, coefficient.lo) <= min(ref.hi, coefficient.hi), "quartic vs sextic")
        check(coefficient.hi - coefficient.lo < Q(1, 10**80), "tight enclosure")
        f = Q(1, n)
        for j, v in enumerate((coefficient.lo, coefficient.hi)):
            check(reciprocal_cost((f, f * f, f * f + f**3 * v)) == n + 3 + j, "threshold sides")
    print("Quartic, concavity and exact decisions across narrow brackets passed.")


def positive_on_box(expr, domain):
    """Map each closed interval onto the compactified nonnegative half-line.

    A strictly positive, complete array of transformed coefficients proves
    strict positivity on every face, including ones mapped to infinity.
    """
    for part in sp.cancel(expr).as_numer_denom():
        variables = list(domain)
        powers = sp.Poly(part, *variables).degree_list()
        for v, degree in zip(variables, powers, strict=True):
            lo, hi = map(sp.Rational, domain[v])
            part = sum(
                co * (lo + hi * v) ** j * (1 + v) ** (degree - j)
                for (j,), co in sp.Poly(part, v).terms()
            )
        poly = sp.Poly(part, *variables)
        check(poly.degree_list() == powers, "degrees")
        check(len(poly.coeffs()) == prod(i + 1 for i in powers) and min(poly.coeffs()) > 0, "box")


def both_levels():
    t, r, z = sp.symbols("t r z")
    H = (t - 1) ** 2 / (2 * t)
    a = H + Q(1, 2)
    d = a * r * r + H * (Q(5, 4) - 2 * r)
    rp = -d.diff(t) / d.diff(r)
    reg = {t: ("1.0476", "1.053"), r: (".168", ".17")}
    for j in [1, -1]:
        q = a - z + z * z / (2 * t**j)
        R = (z - r) ** 2 * q + H * (z - 2 * r + Q(5, 4))
        v = R.diff(t) + rp * R.diff(r)
        box = {**reg, z: (".5", ".63") if j == 1 else (".75", 1)}
        if j == 1:
            positive_on_box(Q(".095") - v, box)
            positive_on_box((z - r - Q(".01")) * q + H - Q(".026"), box)
            positive_on_box((z - r) * q - Q(".026"), box)
        else:
            positive_on_box(v - Q(".18"), box)
            positive_on_box(Q(".04") - z * q - H, box)
        path = R - d
        box = {
            t: ("1.0376", "1.0477"),
            r: (".1646", ".1698"),
            z: (".5625", ".5626") if j == 1 else (".8809", ".8811"),
        }
        positive_on_box(-j * (path.diff(t) + path.diff(r) / 2), box)
    bracket = threshold(130)
    check(0 < bracket.hi - bracket.lo < Q(1, 10**38), "narrow exceptional bracket")
    for i, k in enumerate([bracket.lo, bracket.hi]):
        check(reciprocal_cost((Q(1, 2), Q(1, 4), k)) == 5 + i, "exceptional endpoint")
    n, edges = rounded_example(bracket.lo, epsilon=Q(1, 10**56), bits=196)
    cc = count(n, [(n - 1 - i, n - 1 - j, v, b) for i, j, v, b in edges], 4)
    ref = target((Q(1, 2), Q(1, 4), bracket.lo))
    check(max(abs(a - b) for a, b in zip(cc, ref, strict=True)) < Q(1, 10**56), "tight witness")
    print("Seven whole-box signs and a five-state witness near the endpoint passed.")


def run():
    profile_derivatives()
    concavity()
    both_levels()
    profile_sides()
    arbitrary()


if __name__ == "__main__":
    run()
