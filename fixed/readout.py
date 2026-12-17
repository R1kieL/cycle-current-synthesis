"""Read both minimum sizes from rational conditional waiting transforms.

Rows are the terminal just reached, columns the terminal from which the
next marked jump starts. The matrix entries include the probabilities
of the two possible next directions. All polynomials are over Q, but
the poles and the optimal orientation may be real algebraic.
"""

from dataclasses import dataclass
import sympy as sp
from ports import extract
from realize import check

z, t = sp.symbols("z t")


def p(f):
    return sp.Poly(f, z, domain=sp.QQ)


def sample(n, edges):
    """Generate the two by two observed transform for an independent replay."""
    rates, block, Z = extract(n, edges)
    return ((z * sp.eye(2) - block - Z).inv() * sp.diag(*rates)).applyfunc(sp.cancel)


def infinity(v):
    a, b = map(p, sp.cancel(v).as_numer_denom())
    if a.degree() > b.degree():
        raise ValueError("Expected a finite limit")
    return a.LC() / b.LC() if a.degree() == b.degree() else sp.Rational(0)


def recover(K):
    rates = sp.diag(*(infinity(z * K[i, i]) for i in (0, 1)))
    if min(rates[0, 0], rates[1, 1]) <= 0:
        raise ValueError("Both marked rates are required")
    M = (rates * K.inv() - z * sp.eye(2)).applyfunc(sp.cancel)
    diag = M.applyfunc(infinity)
    if diag[0, 1] or diag[1, 0]:
        raise ValueError("There is an unmarked direct channel")
    Z = (diag - M).applyfunc(sp.cancel)
    if (diag - rates - Z.subs(z, 0)) * sp.ones(2, 1) != sp.zeros(2, 1):
        raise ValueError("Inconsistent exit rates")
    return Z


def nonnegative(D, P):
    """Sign of P at all roots of a real-rooted polynomial D."""
    if P.is_zero:
        return True
    sign = sp.sign(P.LC()) * (-1) ** P.degree()
    for _, tags in sp.intervals([D, P]):
        if 0 in tags and 1 not in tags and sign < 0:
            return False
        if tags.get(1, 0) % 2:
            sign = -sign
    return True


@dataclass(frozen=True)
class Sizes:
    general: int
    ring: int
    shared: int
    saved: int


def classify(Z):
    """Exact residue counts. Raise ValueError outside the triangle class."""
    Z = Z.applyfunc(sp.cancel)
    if any(infinity(v) for v in Z):
        raise ValueError("Return kernels must vanish at infinity")
    if not Z[1, 0] or not Z[0, 1]:
        raise ValueError("Missing alternative path")
    ratio = sp.cancel(Z[0, 1] / Z[1, 0])
    if not ratio.is_Rational or ratio <= 0:
        raise ValueError("A fixed positive balancing ratio is required")
    D = p(1)
    for v in Z:
        D = sp.lcm(D, p(v.as_numer_denom()[1])).monic()
    if not D.is_sqf or not D.nth(0) or D.count_roots(-sp.oo, 0) != D.degree():
        raise ValueError("Need strictly negative simple poles")
    P = [p(sp.cancel(v * D.as_expr())) for v in Z]
    A, B, C, E = P
    determinant = A * E - B * C
    if not all(nonnegative(D, v * D.diff()) for v in P) or not nonnegative(D, determinant):
        raise ValueError("The residues fail entrywise or matrix positivity")

    def number(v):
        return D.degree() - sp.gcd(D, v).degree()

    general = 2 + D.degree() + number(determinant)
    common = D.exquo(sp.gcd(D, B))
    k = common.degree()
    check(k > 0, "shared poles")

    def ratios(a, b):
        return sp.Poly(
            sp.resultant(common.as_expr(), a.as_expr() - t * b.as_expr(), z), t, domain=sp.QQ
        )

    bounds = [ratios(C, E), ratios(A, B)]
    labels = [tag for _, tag in sp.intervals(bounds)]
    low = max(i for i, g in enumerate(labels) if 0 in g)
    high = min(i for i, g in enumerate(labels) if 1 in g)
    if low > high:
        raise ValueError("No common contact ratio")
    saved = max(sum(labels[i].values()) for i in (low, high))
    ring = 2 + k + number(A) + number(E) - saved
    check(general <= ring <= general + (general - 3) // 2, "triangle bounds")
    return Sizes(general, ring, k, ring - general)


def sizes(K):
    return classify(recover(K))


if __name__ == "__main__":
    from records import six, seven, decorate

    for d in (1, 2, 3):
        a = sample(*decorate(d, six))
        b = sample(*decorate(d, seven))
        check(a == b, "waiting transforms")
        print("d", d, sizes(a))
