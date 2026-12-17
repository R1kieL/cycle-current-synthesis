"""A triangle recognition test from double band edges alone.

The reference family is not needed in recognize(). It recovers a low-degree
interpolant from the data, applies the common-pole bound and verifies a
positive completion. Failure of this shortcut is never a rejection.
"""

from dataclasses import dataclass
import sympy as sp

from gaps import z, poly, recover
from readout import nonnegative


def response(A, B):
    """An increasing affine part, simple negative poles and negative residues."""
    return (
        A.degree() == B.degree() + 1
        and A.LC() * B.LC() > 0
        and B.is_sqf
        and B.nth(0) != 0
        and B.count_roots(-sp.oo, 0) == B.degree()
        and sp.gcd(A, B).degree() == 0
        and nonnegative(B, -A * B.diff())
    )


def interpolate(H, R, K, T):
    """Solve R*A + H*B = 0 modulo K with T dividing B."""
    k, u = K.degree(), T.degree()
    for s in range(u, (k + u) // 2):
        cols = [(poly(z**j) * R).rem(K) for j in range(s + 2)]
        cols.extend((poly(z**j) * T * H).rem(K) for j in range(s - u + 1))
        M = sp.Matrix([[p.nth(j) for p in cols] for j in range(k)])
        space = M.nullspace()
        if len(space) != 1:
            continue
        row = list(space[0])
        A = poly(sum(row[j] * z**j for j in range(s + 2)))
        B = T * poly(sum(v * z**j for j, v in enumerate(row[s + 2 :])))
        if B.degree() != s or not response(A, B):
            continue
        if sp.gcd(B, K).degree() == 0 and not (R * A + H * B).rem(K):
            return A, B
    return None


@dataclass(frozen=True)
class Solution:
    total: int
    edges: int
    triples: int
    first: tuple
    last: tuple


def complete(H, R):
    """Given H/R=c+G_1 of degree difference three, test for exact minimum."""
    if H.degree() - R.degree() != 3:
        return None
    c = H.nth(0) / R.nth(0)
    p = c * c - 1
    E = H**2 - p * R**2
    K = sp.gcd(E, E.diff())
    k = K.degree()
    T = sp.gcd(R, sp.gcd(R.diff(), R.diff((z, 2))))
    u = T.degree()
    if not k or not K.is_sqf or K.count_roots(-sp.oo, 0) != k or not T.is_sqf:
        return None
    pair = interpolate(H, R, K, T)
    if pair is None:
        return None
    A, B = pair
    s = B.degree()
    threshold = k + u - s - 1
    if threshold <= s:
        return None
    # Scale each diagonal by sqrt(c^2-1). The completion is rational.
    X = 2 * p * (H * B + R * A) * B
    Y = R * (A**2 - p * B**2)
    g = sp.gcd(X, Y)
    X, Y = X.exquo(g), Y.exquo(g)
    if Y.degree() != threshold or not response(X, Y):
        return None
    at0 = A.nth(0) / B.nth(0)
    if at0 <= 0 or at0 * at0 <= p:
        return None
    if A * A * X - p * (2 * A * B * Y + B * B * X) != 2 * p * (H * B * B * Y).exquo(R):
        return None
    return Solution(3 + 2 * s + threshold, k, u, (A, B), (X, Y))


def recognize(q, data, n0):
    """Return an optimum when the list also excludes a different continuation."""
    L = len(data) + 1
    if n0 > 3 or L < 5:
        return None
    row = recover(3, (L - 3) // 2, q, data)
    if row is None:
        return None
    H, R = row
    val = complete(H, R)
    if val and L >= H.degree() + val.total - 1 - n0:
        return val
    return None
