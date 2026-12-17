"""Rational certificates for the exceptional normalized noise F=1/2."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import sympy as sp

from budget import Box
from realize import check
from short_ring import moderate_example, moderate_equation
from short_ring import (
    root_polynomial,
    level_cost,
    constants,
    h,
    cubic,
    cost,
    rounded_example,
    bisect_zero,
)


def I(x, y=None):
    return Box(Q(x), Q(y if y is not None else x))


def symbolic():
    r, t, z, k, s, p, u = sp.symbols("r t z K s p u")
    one = sp.Integer(1)
    a = h(t) + sp.Rational(1, 2)
    D = (k - sp.Rational(1, 4)) / 6
    c = 1 + h(t)
    G = c + 2 * (z + a * z**2 - h(t) * z**3 + (5 * h(t) / 4 - D) * z**4)
    G = sp.Poly(G * (1 + s * z + p * z * z), z)
    num = sum(G.nth(i) * z**i for i in range(5)) + 2 * u * z**5
    check(
        sp.cancel(G.nth(4) / 2 - (a * p + h(t) * (sp.Rational(5, 4) - s) - D)) == 0,
        "fourth numerator",
    )
    for plus in [True, False]:
        lam = t if plus else 1 / t
        den = 1 + s * z + p * z * z
        L = num + (1 / lam - c) * den
        H = (
            (z * z - s * z + p) * (a - z + z * z / (2 * lam))
            + h(t) * (z - s + sp.Rational(5, 4))
            - D
            - u / z
        )
        check(sp.cancel(L.subs(z, -1 / z) * z**4 / 2 - H) == 0, "root identity")
        reduced = H.subs({s: 2 * r, p: r * r, k: sp.Rational(1, 4) + 6 * cost(t, r), u: 0})
        check(sp.cancel(reduced * 2 * lam / z - cubic(z, t, r, plus)) == 0, "collapsed cubic")
    pol = root_polynomial(r)
    c0, d0 = constants(r)
    C = sp.cancel(c0)
    K = sp.cancel(6 * d0 + sp.Rational(1, 4))
    disc = sp.discriminant(cubic(z, t, r, True), z)
    rem = sp.rem(
        sp.Poly(disc, t, domain=sp.QQ.frac_field(r)),
        sp.Poly(t * t - 2 * C * t + one, t, domain=sp.QQ.frac_field(r)),
    )
    for a0 in rem.all_coeffs():
        a1, b1 = sp.cancel(a0).as_numer_denom()
        check(sp.rem(a1, pol, r) == 0 and sp.gcd(b1, pol) == 1, "two discriminants")
    check(sp.rem(sp.together(level_cost(K)).as_numer_denom()[0], pol, r) == 0, "cost polynomial")
    polyK = sp.Poly(level_cost(k), k)
    check(polyK.count_roots(sp.Rational(1, 4), sp.Rational(7, 20)) == 1, "unique cost root")
    check(level_cost(Q(1, 4)) > 0 > level_cost(Q(7, 20)), "cost orientation")


def double(t, r, plus):
    lam = t if plus else 1 / t
    a = Q(1, 2) + h(t)
    A = -2 * (r + lam)
    B = r * r + 2 * lam * (2 * r + a)
    C = -2 * lam * (r * r + 2 * a * r - h(t))
    rpt = (9 * C - A * B) / (2 * (A**2 - 3 * B))
    return rpt, -A - 2 * rpt


def isolated():
    check(root_polynomial(Q(".1697091")) > 0 > root_polynomial(Q(".1697092")), "r signs")
    r = bisect_zero(root_polynomial, Q(".1697091"), Q(".1697092"), 140)
    c, D = constants(r)
    K = 6 * D + Q(1, 4)
    check(Q(".34250225084898") < K.lo < K.hi < Q(".34250225084899"), "cost enclosure")
    check(Q(".0154170") < D.lo < D.hi < Q(".0154171"), "D enclosure")
    t = I("1.04761433", "1.04761435")
    check(h(t.lo) < c.lo - 1 < c.hi - 1 < h(t.hi), "t enclosure")
    y, z = double(t, r, True)
    v, w = double(t, r, False)
    for val, lo, hi in (
        (y, ".5625", ".5626"),
        (z, "1.309", "1.31"),
        (v, ".8809", ".8811"),
        (w, ".486", ".487"),
    ):
        check(Q(lo) < val.lo < val.hi < Q(hi), "cubic root intervals")
    return t, r, D, y, v


def bounds():
    T, R, D, y, v = isolated()
    # The noise and third-ratio ceiling and monotonicity give t<1.053.
    check(
        (Q("1.087") / Q(".913")) ** 2 > Q(17, 12)
        and Q(".087") ** 3 < (Q(".053") / Q("2.053")) ** 2,
        "maximum level",
    )
    tmax = Q("1.053")
    check(cost(tmax, Q(".168")) < D.lo < D.hi < cost(Q(1), Q(".176")), "moving r")
    hmax = h(tmax)
    check(hmax < Q(".00134"), "maximum h")
    check(Q(".825") ** 4 / 32 < D.lo and cost(Q(1), Q(".175")) < D.lo, "left endpoint")
    check(Q(".5") - Q(".7") + Q(".7") ** 2 / (2 * tmax) > 0, "small Q")
    check(Q(".5") - Q("1.5") + Q("1.5") ** 2 / (2 * tmax) > 0, "large Q")
    check((1 - 1 / tmax) / 2 < Q(".027"), "Q lower bound")
    check(Q(".21") * Q(".027") + hmax * Q("2.75") < D.lo, "between the poles")
    check(
        (1 - tmax**-2) / 2 * (Q(".168") ** 2 - 2 * Q(".168") + Q(5, 4)) / (Q(".168") - 2 * hmax)
        < Q(".29"),
        "first derivative bound",
    )
    check(Q("1.074") / tmax**3 > 4 * Q(".832") * Q(".29") / 2, "positive curvature")
    tv = I("1.0476", "1.053")
    rv = I(".168", ".17")
    hp = (1 - 1 / tv**2) / 2
    a = Q(1, 2) + h(tv)
    rp = -hp * (rv**2 - 2 * rv + Q(5, 4)) / (2 * (a * rv - h(tv)))
    check(Q("-.29") < rp.lo <= rp.hi < Q("-.24"), "r interval derivative")
    for z0, sig in [(Q(".50"), 1), (Q(".63"), -1)]:
        q = Q(1, 2) + hmax - z0 + z0 * z0 / (2 * tmax)
        check((z0 - Q(".168")) ** 2 * q + hmax * (z0 + Q("1.25") - Q(".336")) < D.lo, "cubic sign")
        deriv = 3 * z0 * z0 - 4 * (rv + tv) * z0 + rv**2 + 2 * tv * (2 * rv + a)
        check((deriv * sig).lo > 0, "cubic derivative")
    for start, end, plus in [(500, 630, True), (750, 1000, False)]:
        for j in range(start, end):
            z = Box(Q(j, 1000), Q(j + 1, 1000))
            H = h(tv)
            q = Q(1, 2) + H - z + z * z / (2 * tv) if plus else Q(1, 2) + H - z + z * z * tv / 2
            qp = hp - z * z / (2 * tv**2) if plus else hp + z * z / 2
            der = (z - rv) ** 2 * qp + hp * (z - 2 * rv + Q(5, 4)) - 2 * rp * ((z - rv) * q + H)
            if plus:
                check(der.hi < Q(".095"), ("upper derivative", j, der.hi))
                check(((z - rv - Q(".01")) * q + H).lo > Q(".026"), ("upper loss", j))
                check(((z - rv) * q).lo > Q(".026"), "initial loss")
            else:
                check(der.lo > Q(".18"), ("lower derivative", j, der.lo))
                check((z * q + H).hi < Q(".04"), "lower loss")
    check(2 * Q(".095") * (tmax - T.lo) / Q(".026") < Q(".04"), "pole sum slack")
    check(Q(".04") / Q(".026") * Q(".095") < Q(".18"), "strict incompatibility")
    check(
        2 / tmax + 2 * (1 / tmax**2 - 1) + Q(".336") ** 2 / 2 > Q(".75") * (Q(".38") + 2 / T.lo),
        "large reciprocal",
    )
    # Fixed-pole path through the finite-bias improvement.
    check((6 * cost(T - Q(".01"), R - Q(".005")) + Q(1, 4)).hi < Q(".336"), "overlap")
    for j in range(10):
        tv = T - I(Q(j, 1000), Q(j + 1, 1000))
        rv = R - I(Q(j, 2000), Q(j + 1, 2000))
        H = h(tv)
        hp = (1 - 1 / tv**2) / 2
        a = Q(1, 2) + H
        deriv = hp * (rv**2 + Q(5, 4) - 2 * rv) + a * rv - H
        check(deriv.lo > 0, "increasing cost")
        for z, plus in [(y, True), (v, False)]:
            q = a - z + z * z / (2 * tv) if plus else a - z + z * z * tv / 2
            qp = hp - z * z / (2 * tv**2) if plus else hp + z * z / 2
            der = (z - rv) ** 2 * qp - (z - rv) * q + hp * (z - 2 * rv + Q(5, 4)) - H - deriv
            check(der.hi < 0 if plus else der.lo > 0, "two simple crossings")


def moderate(direct):
    from cycle import target
    from itertools import permutations

    p = sp.Symbol("p")
    eq, H, x = moderate_equation(p)
    polynomial = sp.Poly(sp.cancel(eq), p, domain=sp.QQ)
    lo, hi = Q(".31075"), Q(".31076")
    check(polynomial.degree() == 6 and polynomial.count_roots(lo, hi) == 1, "one real root")
    check(polynomial.eval(lo) > 0 > polynomial.eval(hi), "signs")
    _, Hb, xb = moderate_equation(Box(lo, hi))
    hb = Hb / xb
    check(
        Q(".0264") < Hb.lo < Hb.hi < Q(".0266") and Q(".0869") < xb.lo < xb.hi < Q(".0873"),
        "moderate return intervals",
    )
    check(Q(".303") < hb.lo < hb.hi < Q(".305") and lo - hb.hi > Q(".0059"), "leaf mass")
    check(
        Q(".305") / (Q(".0059") * Q(".0869")) < 600 and 1 / (13 * (1 - 2 * lo)) > Q(1, 5),
        "rate bounds",
    )
    bracket, rates = moderate_example()
    obs = target(("1/2", "1/4", "17/50"))
    check(all(Q(1, 5) < r < 600 for _, _, r, _ in rates), "rounded rates")
    check(
        max(abs(a - b) for a, b in zip(direct(5, rates), obs, strict=True)) < Q(1, 10**32),
        "moderate generator",
    )

    # Compute every coefficient in the tilted determinant modulo the sextic in p.
    def field(r):
        num, den = sp.cancel(r).as_numer_denom()
        y = sp.Poly(num, p, domain=sp.QQ)
        z = sp.Poly(den, p, domain=sp.QQ)
        return (y * z.invert(polynomial)).rem(polynomial)

    zero = field(0)
    one = field(1)
    h = H / x
    d = [p - h, p - h, 1 - 2 * p]
    matrix = [[[zero] * 5 for _ in range(5)] for _ in range(5)]

    def edge(i, j, v, mark):
        f = field(v)
        matrix[i][i][0] += f
        for k in range(5):
            matrix[i][j][k] -= f.mul_ground(sp.Rational(mark**k, sp.factorial(k)))

    for i, q in enumerate([Q(1, 10), Q(1, 14), Q(1, 14)]):
        j = (i + 1) % 3
        edge(i, j, 1 / ((1 - q) * d[i]), int(i == 2))
        edge(j, i, q / ((1 - q) * d[j]), -int(i == 2))
        if i < 2:
            edge(i, i + 3, h / (x * d[i]), 0)
            edge(i + 3, i, 1 / x, 0)
    for i in range(5):
        for k, val in enumerate(obs, 1):
            matrix[i][i][k] = field(val / sp.factorial(k))
    total = [zero] * 5
    for perm in permutations(range(5)):
        if any(matrix[i][j][0].is_zero for i, j in enumerate(perm)):
            continue
        inv = sum(i > j for pos, i in enumerate(perm) for j in perm[pos + 1 :])
        a = [one if inv % 2 == 0 else -one] + [zero] * 4
        for i, j in enumerate(perm):
            b = matrix[i][j]
            a = [
                sum((a[v] * b[k - v] for v in range(k + 1)), zero).rem(polynomial)
                for k in range(5)
            ]
        total = [x + y for x, y in zip(total, a, strict=True)]
    check(all(y.is_zero for y in total), "exact five-state determinant")
    print("Moderate-rate five-state witness passed the full determinant modulo its sextic.")


def check_short(direct):
    symbolic()
    bounds()
    moderate(direct)
    from cycle import target

    for k in (".336", ".34", ".34249"):
        N, rates = rounded_example(k)
        goal = target(("1/2", "1/4", k))
        check(
            max(abs(x - y) for x, y in zip(direct(N, rates), goal, strict=True)) < Q(7, 10**23),
            "finite five-state realization",
        )
    print("Short-ring exceptional endpoint, interval comparisons and 3 full generators passed.")
