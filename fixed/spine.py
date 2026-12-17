"""Exact tests for longer rings from a complete signed transition record.

The input is K as in readout.py. The cross return is a rational function
with numerator degree zero or one after reduction. The linear case here
requires every pole to be shared and the rank-two poles to be rational.
The rank-one poles can be algebraic. The answer concerns a single cycle.
"""

from dataclasses import dataclass
from fractions import Fraction as R
from itertools import product
import sympy as sp

from chain import dimensions
from readout import p, z, recover, nonnegative, sample
from realize import check, series, rational


@dataclass(frozen=True)
class Result:
    n: int
    linear: int
    total: int
    cut: object = None
    position: int | None = None
    assignments: tuple = ()


def validate(K):
    Z = recover(K)
    if not Z[0, 1] or not Z[1, 0]:
        raise ValueError("No alternative path")
    ratio = sp.cancel(Z[0, 1] / Z[1, 0])
    if not ratio.is_Rational or ratio <= 0:
        raise ValueError("A positive constant terminal balance is necessary")
    shape = dimensions(K)
    D = p(1)
    for v in Z:
        D = sp.lcm(D, p(v.as_numer_denom()[1])).monic()
    U, V, W, T = (p(sp.cancel(v * D.as_expr())) for v in Z)
    det = U * T - V * W
    if not all(nonnegative(D, s) for s in (U * D.diff(), T * D.diff(), det)):
        raise ValueError("The balanced residue matrix is not positive semidefinite")
    A, B = map(p, Z[0, 1].as_numer_denom())
    if A.LC() / B.LC() <= 0:
        raise ValueError("The first nonzero off-diagonal term must be positive")
    return shape, D, (U, V, W, T), A, B


def hankels(left, theta, k):
    """Moment matrices of x_i/(t_i-theta), without solving for the poles."""
    numerator, denominator = map(p, sp.cancel(left).as_numer_denom())
    check(numerator.degree() + 1 == denominator.degree(), "left relative degree")
    mu = series(
        [R(t) for t in numerator.all_coeffs()], [R(t) for t in denominator.all_coeffs()], 2 * k
    )
    moments = [R(left.subs(z, -theta))]
    for i, u in enumerate(mu):
        moments.append((-1) ** i * u + theta * moments[-1])
    return tuple(
        R(sp.Matrix(j + 1, j + 1, lambda a, b: moments[a + b]).det()) for j in range(k - 1)
    )


def classify(K):
    """Return a minimum or raise ValueError for an incompatible input.

    NotImplementedError denotes a shape beyond the scope of this shortcut.
    No tolerance is used to choose a zero or a sign.
    """
    shape, D, (U, V, W, T), A, B = validate(K)
    n, M = shape.period, shape.linear
    if A.degree() == 0:
        return Result(n, M, M)
    if A.degree() != 1 or B.degree() != D.degree():
        raise NotImplementedError("Use a constant numerator or one zero with all poles shared")
    theta = R(A.nth(0) / A.nth(1))
    if theta <= 0:
        raise ValueError("A connected silent path has positive cross return at zero")
    # A shared rank-two pole contributes the interval [c^2/v,u].
    P = D.exquo(sp.gcd(D, U * T - V * W))
    special = sorted((-R(q), m) for q, m in P.ground_roots().items())
    if len(special) != P.degree():
        raise NotImplementedError("This implementation requires rational rank-two poles")
    active = []
    for t, m in special:
        den = D.diff().eval(-t)
        lo = R(V.eval(-t) * W.eval(-t) / (den * T.eval(-t)))
        hi = R(U.eval(-t) / den)
        check(0 < lo < hi and m == 1, "box")
        active.append((t, lo, hi))
    k = D.degree()
    check(k == n - 1 and M == 2 + k + len(active), "dimensions")
    values = {}
    for bits in product((0, 1), repeat=len(active)):
        chosen = tuple((v[0], v[b + 1]) for v, b in zip(active, bits, strict=True))
        left = U.as_expr() / D.as_expr() - sum(
            (v[2] - x) / (z + t) for v, (t, x) in zip(active, chosen, strict=True)
        )
        dets = hankels(sp.cancel(left), theta, k)
        if 0 in dets:
            return Result(n, M, M, theta, dets.index(0), chosen)
        values[bits] = dets
    for bits, det in values.items():
        for i, b in enumerate(bits):
            if b:
                continue
            other = bits[:i] + (1,) + bits[i + 1 :]
            for j, (a, c) in enumerate(zip(det, values[other], strict=True)):
                if a * c >= 0:
                    continue
                bary = a / (a - c)
                chosen = []
                for l, ((t, lo, hi), digit) in enumerate(zip(active, bits, strict=True)):
                    w = bary if i == l else digit
                    chosen.append((t, lo + (hi - lo) * w))
                check(0 < bary < 1, "interior crossing")
                return Result(n, M, M + 1, theta, j, tuple(chosen))
    raise ValueError("No leaf position and no contact weights satisfy the determinant test")


def gram_coordinates(x, z01, k, n, position):
    """A rational, generally unnormalized, orthogonal basis for the spine."""

    def moments(f, count):
        num, den = map(p, sp.cancel(f).as_numer_denom())
        u = [R(0)] * (den.degree() - num.degree() - 1) + [R(v) for v in num.all_coeffs()]
        d = [R(v) for v in den.all_coeffs()]
        return [(-1) ** j * b for j, b in enumerate(series(u, d, count))]

    seq = moments(x, 2 * k)
    G = sp.Matrix(k, k, lambda i, j: seq[i + j])
    first = sp.eye(k)[:, 0]
    last = G.inv() * sp.Matrix(moments(z01, k))
    T = G.inv() * sp.Matrix(k, k, lambda i, j: seq[i + j + 1])

    def residual(w, base):
        for u in base:
            w = w - u * ((u.T * G * w)[0] / (u.T * G * u)[0])
        return w

    def vectors(v, length):
        basis = []
        while len(basis) < length:
            a = residual(v, basis)
            check((a.T * G * a)[0] > 0, "Krylov rank")
            basis.append(a)
            v = -T * a
        return basis

    m = n - 2
    if position is None:
        basis = vectors(first, k)
    else:
        basis = vectors(first, position + 1)
        other = vectors(last, m - position - 1)
        basis.extend(reversed(other))
        basis.append(residual(-T * basis[position], basis))
    W = sp.Matrix.hstack(*basis)
    check(W.det() != 0, "path basis")
    norms = W.T * G * W
    check(norms == sp.diag(*norms.diagonal()) and min(norms.diagonal()) > 0, "orthogonality")
    return T, G, first, last, W


def build(K):
    """Return exact positive rational rates at the minimum found by classify.

    Even when the simple spectral nodes are irrational, the Gram matrices
    and unnormalized path vectors can be computed over the rationals.
    """
    from realize import path_rates
    from chain import rates

    result = classify(K)
    Z = recover(K)
    z01, z10 = Z[0, 1], Z[1, 0]
    P = p(z01.as_numer_denom()[1]).monic()
    k = P.degree()
    # Project the left term onto the factors of the cross denominator.
    U, D = map(p, Z[0, 0].as_numer_denom())
    tail = D.exquo(P)
    left = (U * sp.invert(tail, P)).rem(P)
    x = left.as_expr() / P.as_expr()
    for t, val in result.assignments:
        x -= (left.eval(-t) / P.diff().eval(-t) - val) / (z + t)
    T, G, a, b, W = gram_coordinates(sp.cancel(x), z01, k, result.n, result.position)
    out = sp.Matrix.hstack(a, b * sp.cancel(z10 / z01)).T * G * W
    back = W.inv() * sp.Matrix.hstack(a, b)
    H = W.inv() * T * W
    v = H.inv() * back * sp.ones(2, 1)
    check(min(v) > 0 and min(out) >= 0 and min(back) >= 0, "positive terminal coupling")
    r0, r1 = map(R, rates(K))
    edges = [(0, 1, r0, 1), (1, 0, r1, -1)]
    for i in range(2):
        for j in range(k):
            if out[i, j] or back[j, i]:
                edges.extend(
                    [(i, j + 2, R(out[i, j] * v[j]), 0), (j + 2, i, R(back[j, i] / v[j]), 0)]
                )
    for i in range(k):
        for j in range(k):
            if i != j and H[i, j]:
                edges.append((2 + i, 2 + j, R(-H[i, j] * v[j] / v[i]), 0))
    P = (out * (z * sp.eye(k) + H).inv(method="DM") * back).applyfunc(sp.cancel)
    priv = (Z - P).applyfunc(sp.cancel)
    check(priv[0, 1] == priv[1, 0] == 0, "cross return")
    nxt = k + 2
    for i in range(2):
        F = priv[i, i]
        if F == 0:
            continue
        U, D = map(p, F.as_numer_denom())
        C, N = F.subs(z, 0), U.LC() / D.LC()
        leaf = sp.cancel((N / F - N / C) / z - 1)
        edges.extend([(i, nxt, R(C), 0), (nxt, i, R(N / C), 0)])
        if leaf:
            num, den = ([R(t) for t in reversed(p(g).all_coeffs())] for g in leaf.as_numer_denom())
            for f, g in path_rates(num, den):
                edges.extend([(nxt, nxt + 1, f, 0), (nxt + 1, nxt, g, 0)])
                nxt += 1
        nxt += 1
    check(
        min(e[2] for e in edges) > 0 and nxt == result.total and len(edges) == 2 * nxt,
        "positive minimum graph",
    )
    check(sample(nxt, edges) == K.applyfunc(sp.cancel), "exact marked record")
    return nxt, edges


def printed_example():
    """The example with left weight 23 in the text."""
    u = [24, 15, 15, 15]
    c = [1, 3, -9, 5]
    v = [R(1, 22), R(3, 5), R(27, 5), R(5, 3)]
    Z = sum(
        (
            sp.Matrix([[a, b], [b, d]]) / (z + i)
            for i, (a, b, d) in enumerate(zip(u, c, v, strict=True), 1)
        ),
        sp.zeros(2),
    )
    E = sp.diag(43, R(1423, 330))
    K = ((z * sp.eye(2) + E - Z).inv() * sp.diag(2, 1)).applyfunc(sp.cancel)
    for x in (22, 23, 24):
        left = x / (z + 1) + sum(15 / (z + i) for i in range(2, 5))
        check(
            hankels(sp.cancel(left), R(3, 2), 4)
            == (-2 * (x - 23), -8 * (31 * x - 135), -480 * (41 * x - 15)),
            "three determinant identities",
        )
    check(classify(K) == Result(5, 7, 8, R(3, 2), 0, ((R(1), R(23)),)), "printed optimum")
    return K


def example(n, position=0, private=(1, 1), leaf=True):
    """Positive rational rates giving an exact test at any interior position.

    The symmetric hidden matrix is I plus a weighted graph Laplacian.
    The extra interior leaf is optional. Private returns share pole -1.
    """
    m = n - 2
    if not 0 <= position < m or len(private) != 2 or min(private) < 0:
        raise ValueError("Use n>=3, an internal position and two nonnegative private strengths")
    k = m + int(leaf)
    H = sp.eye(k)
    pairs = [(j, j + 1, 1) for j in range(m - 1)]
    if leaf:
        pairs.append((position, m, sp.Rational(1, 4 * k * k)))
    for i, j, v in pairs:
        H[i, i] += v
        H[j, j] += v
        H[i, j] = H[j, i] = -v
    B = sp.zeros(2, k)
    B[0, 0] = B[1, m - 1] = 1
    w = H.inv() * B.T * sp.ones(2, 1)
    edges = [(0, 1, R(2), 1), (1, 0, R(1), -1)]
    for i, j, v in pairs:
        edges.extend(
            [(2 + i, 2 + j, R(v * w[j] / w[i]), 0), (2 + j, 2 + i, R(v * w[i] / w[j]), 0)]
        )
    for i, j in enumerate((0, m - 1)):
        edges.extend([(i, 2 + j, R(w[j]), 0), (2 + j, i, R(1 / w[j]), 0)])
    nxt = 2 + k
    for i, x in enumerate(private):
        if x:
            edges.extend([(i, nxt, rational(x), 0), (nxt, i, R(1), 0)])
            nxt += 1
    return nxt, edges


def audit(extended=False):
    check(build(printed_example())[0] == 8, "eight-state reconstruction")
    nchecks = 0
    for n in range(3, 8 if extended else 6):
        for position in range(n - 2):
            for private in ((0, 0), (1, 1)):
                data = example(n, position, private)
                ans = classify(sample(*data))
                check(
                    ans.n == n and ans.linear == n + 1 + private[0] and ans.total == data[0],
                    "weighted path and shared zero",
                )
                if not private[0]:
                    check(ans.position == position, "unique position in these examples")
                if (n <= 5 or position == 1) and extended:
                    build(sample(*data))
                nchecks += 1
        bare = classify(sample(*example(n, leaf=False)))
        check(bare.n == n and bare.linear == bare.total == n + 1, "constant numerator")
        if extended:
            build(sample(*example(n, leaf=False)))
        nchecks += 1
    print(nchecks, "longer path examples with zero or one cross-return zero")


if __name__ == "__main__":
    audit(True)
