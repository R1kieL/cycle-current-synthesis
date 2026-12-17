"""Exact minimum at each order with arbitrary topology and one marked channel.

The inputs are the seven-state example of invisible.py, with C1=1.
This script uses rational sign certificates for all decisions. The optional
rounded witnesses are generated separately and checked from rate matrices.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from functools import cache
from itertools import combinations_with_replacement
from math import factorial, prod
import sympy as sp

from invisible import list_at, z
from drive import jet
from budget import interval
from cycle import target
from generator import count
from realize import check, compose

Q = sp.Rational


def poly(f):
    return sp.Poly(f, z, domain=sp.QQ)


@cache
def coefficients():
    B = jet(list_at(1, 13))
    out = []
    for sign in (1, -1):
        exp = compose([R(sign**j, factorial(j)) for j in range(14)], B, 14)
        exp[0] = R(0)
        out.append(exp)
    return out


@cache
def matrix(n):
    """a(e^B-1)+b(e^-B-1), rows of degree 1 to 13, low powers first."""
    return sp.Matrix(
        [
            [v[k - j] if k >= j else 0 for v in coefficients() for j in range(n - 1)]
            for k in range(1, 14)
        ]
    )


@dataclass(frozen=True)
class Equation:
    a: object
    b: object
    H: object


def equation(n, L, values=()):
    """Monic inverse equation, imposing extra coefficients by column index."""
    M = matrix(n)
    E = M[n - 1 : L, :]
    rhs = [1] + [0] * (L - n)
    for j, v in values:
        E = E.col_join(sp.eye(2 * n - 2)[j, :])
        rhs.append(Q(v))
    check(E.is_square and E.det() != 0, "unique inverse")
    x = E.inv() * sp.Matrix(rhs)
    P = M[:n, :] * x
    check(P[-1] == 1 and M[n:L, :] * x == sp.zeros(L - n, 1), "monic and matching")
    a, b = [poly(sum(c * z**j for j, c in enumerate(row))) for row in (x[: n - 1], x[n - 1 :])]
    H = poly(sum(c * z**j for j, c in enumerate(P, 1))) + a + b
    check(H.nth(0) == a.nth(0) + b.nth(0), "untilted zero")
    return Equation(a, b, H)


def perron(ends, spans, start):
    """Exclude all candidates at a terminal-deletion Perron root."""
    points = [start, *(x for span in spans for x in span), Q(0)]
    for G in ends:
        for x, y in zip(points[::2], points[1::2], strict=True):
            check(G.H.eval(y) > 0 and G.H.count_roots(x, y) == 0, "positive on complement")
    for left, right in spans:
        for A, B in combinations_with_replacement(ends, 2):
            # Endpoint polynomials and their polarization.
            delta = A.H * B.H - 2 * (A.a * B.b + A.b * B.a)
            check(
                delta.eval(left) < 0
                and delta.eval(right) < 0
                and delta.count_roots(left, right) == 0,
                "negative discriminant on segment",
            )


def lower():
    """Exclusions with and without a direct silent channel."""
    G = equation(2, 3)
    check(G.H.nth(1) ** 2 < 4 * G.H.nth(0), "no real pair of terminal diagonal entries")
    check(equation(3, 6).a.nth(1) < 0, "negative forward coefficient")
    spans = [(Q("-10.3"), Q("-7.4")), (Q("-4.5"), Q("-1"))]
    ends = [equation(4, 8, ((j, 0),)) for j in (2, 5)]
    for i, G in enumerate(ends):
        check((G.b if i == 0 else G.a).nth(2) > 0, "bounded parameter segment")
    perron(ends, spans, -sp.oo)

    # No silent direct channel forces both top coefficients to vanish.
    check(matrix(2)[3:5, :].det() != 0, "no triangle through five")
    perron([equation(4, 7, ((2, 0), (5, 0)))], spans, -sp.oo)
    G = equation(5, 10, ((3, 0), (7, 0)))
    cut = Q("5.5")
    perron([G], [spans[1]], -cut)
    # A Perron value below -5.5 forces every unmarked principal
    # block omitting at least one terminal to remain stable there.
    check(G.H.diff().eval(-cut) > 35 and 5 * (G.H.nth(4) / 5 - cut) ** 4 < Q(".06"), "trace bound")

    # At order twelve there is no admissible five-state equation.
    M = matrix(5)[5:13, :]
    null = M[:7, :].nullspace()
    check(
        len(null) == 1 and null[0][7] != 0 and Q("-.114") < null[0][3] / null[0][7] < Q("-.113"),
        "opposite leading coefficients",
    )
    det = R(M.det())
    check(det.numerator * pow(det.denominator, -1, 1009) % 1009 == 329, "rank eight check")
    return det


@dataclass(frozen=True)
class Fit:
    n: int
    L: int
    p: Equation
    times: tuple
    m: R
    D: object
    J: object


def fit(n, *, unique=False):
    """Interpolate a, b, H and form the product of the two principal minors."""
    L, values, times, m = {
        3: (5, [(1, ".04")], ["4.25"], "10"),
        4: (7, [(2, ".05"), (5, ".002")], ["6", "6.5"], "4.25"),
        5: (11, [(7, ".00836")], ["4.13", "4.36", "7.81"], "6.27"),
    }[n]
    if unique:
        if n != 5:
            raise ValueError("The separate no-parallel example has five states")
        L, values, times, m = 9, [(3, 0), (7, 0), (0, 2120)], ["4.315", "4.36", "6.5"], "7"
    G = equation(n, L, values)
    check(G.a.degree() == G.b.degree() == n - 2 - int(unique), "parallel convention")
    check(min(*G.a.all_coeffs(), *G.b.all_coeffs()) > 0, "positive nonzero coefficients")
    times = tuple(map(R, times))
    D = poly(prod(z + t for t in times))
    J = G.H * D + D**2 * Q(m) + (G.a * G.b).mul_ground(1 / Q(m))
    check(J.degree() == 2 * n - 2 and J.LC() == 1, "principal minors")
    return Fit(n, L, G, times, R(m), D, J)


def real_interlacing(F):
    """Alternating signs supply one root of each factor in every gap."""
    G = F.p
    points = {3: ("3", "8"), 5: ("2.94", "4.31", "5.95", "8.85")}[F.n]
    y = tuple(map(R, points))
    check(0 < y[0] and F.J.eval(0) > 0 and all(F.J.eval(-p) < 0 for p in y), "root separators")
    for i, t in enumerate(F.times):
        check(y[i] < t < y[i + 1] and F.J.eval(-t) > 0, "interlacing")
        check((-1) ** i * G.a.eval(-t) > 0 and (-1) ** i * G.b.eval(-t) > 0, "positive residues")


# Centers for the roots of J(-z). Rows give the two real factors,
# with nonreal conjugate pairs specified by real and imaginary parts.
CENTERS = {
    4: ((("3.034",), ("9.009", "2.176")), (("2.842",), ("6.452", ".259"))),
    5: (
        (("2.917162", "4.317897"), ("8.558842", ".811133")),
        (("2.962503", "4.320786", "4.989817", "6.429476"), ()),
    ),
}


def complex_fit(F):
    """Isolate roots by rational disks and bound every residue via intervals."""
    e = R(1, 1000) if F.n == 4 else R(1, 10**6)
    centers = []
    contributions = []
    for real, pair in CENTERS[F.n]:
        centers.extend(map(Q, real))
        if pair:
            y, h = map(Q, pair)
            centers.extend([y + sp.I * h, y - sp.I * h])

        def evaluate(t, real=real, pair=pair):
            val = prod(interval(x, e) - t for x in real)
            if pair:
                y, h = pair
                val *= (interval(y, e) - t) ** 2 + interval(h, e) ** 2
            return val

        check(evaluate(0).lo > 0, "positive constant")
        contributions.append([-evaluate(t) / R(F.D.diff().eval(-t)) for t in F.times])
    for v in (F.p.a, F.p.b):
        contributions.append([interval(R(v.eval(-t) / F.D.diff().eval(-t))) for t in F.times])
    for row in contributions:
        check(
            min(t.lo for t in row[:-1]) > 0 and (row[-2] + row[-1]).lo > 0,
            "one positive pair after mixing",
        )
    check(len(centers) == F.J.degree(), "all roots")
    for j, c in enumerate(centers):
        for d in centers[:j]:
            check(sp.expand((c - d) * sp.conjugate(c - d)) > 4 * e**2, "disjoint disks")
        p = sp.Poly(F.J.as_expr().subs(z, z - c), z, extension=sp.I)
        v = [tuple(map(abs, sp.expand(p.nth(k)).as_real_imag())) for k in range(len(centers) + 1)]
        lead = e * max(v[1])
        tail = sum((a + b) * e**k for k, (a, b) in enumerate(v) if k != 1)
        check(lead > tail, "one simple root by Rouche")


def confirm():
    lower()
    for n in (3, 4, 5):
        F = fit(n)
        if n == 4:
            complex_fit(F)
        else:
            real_interlacing(F)
    complex_fit(fit(5, unique=True))
    print("No parallel channel. At L=2-4, 5-6, 7-9, 10+ the minima are 3, 4, 5, 6.")
    print("Arbitrary topology. At L=2, 3-5, 6-7, 8-11, 12+ the minima are 2, 3, 4, 5, 6.")


def factors(F, digits):
    """Rational approximations to the two real factors, for generator replay only."""

    def dec(x):
        return Q(str(sp.N(x, digits)))

    roots = sp.nroots(F.J, n=digits + 8, maxsteps=400)
    reals = sorted([dec(-x) for x in roots if x.is_real])
    if F.n != 4 and F.L != 9:
        check(len(reals) == 2 * (F.n - 1), "interlacing roots")
        return tuple(poly(prod(z + x for x in reals[j::2])) for j in (0, 1))
    pairs = sorted([(dec(-sp.re(v)), dec(sp.im(v))) for v in roots if sp.im(v) > 0])
    if F.L == 9:
        check(len(reals) == 6 and len(pairs) == 1, "two quartic factors")
        y, h = pairs[0]
        return poly((z + reals[0]) * (z + reals[2]) * ((z + y) ** 2 + h**2)), poly(
            prod(z + reals[i] for i in (1, 3, 4, 5))
        )
    check(len(pairs) == len(reals) == 2, "two cubic factors")
    return tuple(
        poly((z + x) * ((z + y) ** 2 + h**2)) for x, (y, h) in zip(reals, pairs, strict=True)
    )


def rounded(n, digits=68, *, unique=False):
    """Positive rate approximation. Recompute row sums at the end."""
    return approximate(fit(n, unique=unique), digits)


def approximate(F, digits, *, balanced=False):
    """A separate rounded-rate replay of a certified factorization."""
    n = F.n
    unique = F.p.a.degree() < n - 2
    G = F.p
    D = F.D
    L, R1 = factors(F, digits)
    # The columns are the return directions to the two terminals.
    entry = []
    back = []
    m = Q(F.m)
    for t in F.times:
        den = D.diff().eval(-t)
        x = -L.eval(-t) / den
        y = G.b.eval(-t) / (m * den)
        w = G.a.eval(-t) / den
        entry.append([x, w])
        back.append([Q(1), y / x])
        check(abs(w * y / x + R1.eval(-t) / den) < Q(1, 10 ** (digits - 10)), "outer product")
    A = sp.Matrix(entry).T
    B = sp.Matrix(back)
    T = -sp.diag(*F.times)
    if balanced:
        # The metric on these hidden coordinates is diag(R_i[0,0]).
        j = 0 if F.L == 5 else 1
        top, bot = A[0, j], A[0, j + 1]
        high = -A[1, j] / A[1, j + 1]
        check(high > 1 and top > 0 and bot > 0, "balanced mixing")
        r = (1 + high) / 2
        W = sp.eye(3)
        W[j : j + 2, j : j + 2] = sp.Matrix([[1, 1], [-top / (bot * r), r]])
        metric = W.T * sp.diag(*list(A[0, :])) * W
        check(metric == sp.diag(*metric.diagonal()), "diagonal hidden metric")
        A, B, T = A * W, W.inv() * B, W.inv() * T * W
    elif n == 4 or unique:
        # The two generating rays strictly contain every input direction
        # and the slow eigenvector. Require strictly positive outputs.
        def ray(sign):
            inner = max(Q(0), *(sign * B[-1, j] / B[-2, j] for j in (0, 1)))
            outer = min(
                [inner + 2] + [-sign * A[i, -2] / A[i, -1] for i in (0, 1) if sign * A[i, -1] < 0]
            )
            check(outer > inner, "strictly positive factorization")
            return sign * (inner + outer) / 2

        W = sp.Matrix([[1, 1], [ray(-1), ray(1)]])
        if unique:
            W = sp.diag(1, W)
        A, B, T = A * W, W.inv() * B, W.inv() * T * W
    check(min(A) > 0 and min(B) > 0, "positive couplings")
    # At zero frequency the left equation fixes the terminal ratio.
    u = sp.Matrix([1, L.eval(0) / (D.eval(0) + G.b.eval(0) / m)])
    h = u.col_join((-T).inv() * B * u)
    check(min(h) > 0, "positive diagonal change")
    transitions = [(0, 1, Q(1), 1), (1, 0, m, -1)]
    if not unique:
        transitions.extend([(0, 1, G.b.LC() / m, 0), (1, 0, G.a.LC(), 0)])
    for i in range(2):
        for j in range(n - 2):
            transitions.extend([(i, j + 2, A[i, j], 0), (j + 2, i, B[j, i], 0)])
    for i in range(n - 2):
        for j in range(n - 2):
            if i != j and T[i, j]:
                transitions.append((i + 2, j + 2, T[i, j], 0))
    scale = 10**digits

    def rounded_rate(v):
        return R(int((v * scale + Q(1, 2)) // 1), scale)

    return tuple((i, j, rounded_rate(a * h[j] / h[i]), k) for i, j, a, k in transitions)


def replay(digits=68):
    for n, L in ((3, 5), (4, 7), (5, 11), (5, 9)):
        rates = rounded(n, digits, unique=L == 9)
        check(
            sum({a, b} == {0, 1} for a, b, _, _ in rates) == (2 if L == 9 else 4), "channel count"
        )
        check(
            all(
                r > 0 and any((b, a, -k) == (i, j, h) for i, j, _, h in rates)
                for a, b, r, k in rates
            ),
            "strict paired rates",
        )
        observed = count(n, rates, L + 1)
        ref = target(list_at(1, L + 1))
        error = [abs(a - b) for a, b in zip(observed, ref, strict=True)]
        check(
            max(error[:-1]) < R(1, 10 ** (digits - 12)) and error[-1] > R(1, 5000),
            "independent tilted generator",
        )
        print(
            "States",
            n,
            "through",
            L,
            "max absolute error",
            float(max(error[:-1])),
            "next absolute difference",
            float(error[-1]),
        )


if __name__ == "__main__":
    confirm()
    replay()
