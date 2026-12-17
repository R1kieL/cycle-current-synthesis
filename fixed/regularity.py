"""Exclude a critical value on the saturated six-state family.

Variables q_i label the edge *opposite* vertex i. The proof in the
observation-time manuscript gives the reduced scalar objective and its
error bounds. Intervals are closed. Only the three updated mass intervals
are rounded out, to keep the numerators short. No search file is required.
"""

from collections import Counter
from fractions import Fraction as R
from math import prod

from drive import bias
from budget import Box, interval as box
from realize import check

Q = bias("1/9")
H = R(1, 11000)
TOL = R(1, 10**9)
ERR = box(0, TOL)
UNIT = Box(R(0), R(1))
CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))
GRID = 10**14


def intersect(*spans):
    lo = max(x.lo for x in spans)
    hi = min(x.hi for x in spans)
    return Box(lo, hi) if lo <= hi else None


def outward(span):
    return Box(R((GRID * span.lo) // 1, GRID), R(-((-GRID * span.hi) // 1), GRID))


def maxabs(span):
    return max(abs(span.lo), abs(span.hi))


def edge(q):
    C = [(1 - x) * (1 - Q / x) / (1 - Q) for x in q]
    s = [(1 + x) / (1 - x) for x in q]
    a = prod(1 - x for x in q) / (1 - Q)
    B = [(s[j] + s[k]) / 2 for i, j, k in CYCLIC]
    return C, s, a, B


def local(p, C, B):
    Y = [C[k] * p[j] + C[j] * p[k] for i, j, k in CYCLIC]
    A = [x * (x - 4 * H) for x in C]
    L = (R(7, 4) + H * sum(c * y for c, y in zip(B, Y, strict=True))) / (1 - H * sum(B)) + ERR
    v = [L + y for y in Y]
    U = [2 * H * (B[j] * v[j] * C[k] + B[k] * v[k] * C[j]) for i, j, k in CYCLIC]
    return Y, A, L, U


def contract(C, s, a, B, p):
    """Enclose the two independent p-gradient equations by a 2x2 solve."""
    _, A, _, U = local(p, C, B)
    D = [A[i] - a * a * p[i] for i in range(3)]
    if min(D[2].lo, D[1].lo) <= 0:
        return p
    off = []
    rhs = []
    for j, k in ((1, 2), (2, 1)):
        # C0-Cj = a*(s_j-s_0)/2 >= 0.
        diff = intersect(A[0] - A[j], a * (s[j] - s[0]) * (C[0] + C[j] - 4 * H) / 2, UNIT)
        if diff is None:
            return None
        off.append(1 - diff / D[k])
        rhs.append(1 + (U[0] - U[j] + ERR) / D[k])
    t, v = off
    x, y = rhs
    det = 4 - t * v
    if det.lo <= 0:
        return p
    p1 = intersect(p[1], (2 * x - t * y) / det)
    p2 = intersect(p[2], (2 * y - v * x) / det)
    if p1 is None or p2 is None:
        return None
    p0 = intersect(p[0], (det - (2 - v) * x - (2 - t) * y) / det, 1 - p1 - p2)
    if p0 is None:
        return None
    return [outward(v) for v in (p0, p1, p2)]


def objective(q, p, L):
    C, _, a, B = edge(q)
    y, A, _, _ = local(p, C, B)
    return (
        R(7, 2) * (L + H)
        - L * L
        - sum(A[i] * p[j] * p[k] for i, j, k in CYCLIC)
        + a * a * prod(p)
        + H * sum(c * (L + v) ** 2 for c, v in zip(B, y, strict=True))
        - 4 * H**2 * (1 - H * sum(B))
    )


def gradients(q, p, L):
    C, _, a, B = edge(q)
    y = [C[k] * p[j] + C[j] * p[k] for i, j, k in CYCLIC]
    v = [L + z for z in y]
    A = [x * (x - 4 * H) for x in C]
    dp = []
    dq = []
    for i, j, k in CYCLIC:
        U = 2 * H * (B[j] * v[j] * C[k] + B[k] * v[k] * C[j])
        dp.append(-A[j] * p[k] - A[k] * p[j] + a * a * p[j] * p[k] + U)
        w = (Q / q[i] - q[i]) / (1 - Q)
        dz = q[i] / (1 - q[i]) ** 2
        dq.append(
            -(2 * C[i] - 4 * H) * w * p[j] * p[k]
            - 2 * a * a * q[i] / (1 - q[i]) * prod(p)
            + H * dz * (v[j] ** 2 + v[k] ** 2)
            + 2 * H * w * (B[j] * p[k] * v[j] + B[k] * p[j] * v[k])
            + 8 * H**3 * dz
        )
    dl = R(7, 2) - 2 * L + 2 * H * sum(c * t for c, t in zip(B, v, strict=True))
    return dp, dq, dl


def gap(v):
    return max(t.lo for t in v) - min(t.hi for t in v)


def test(lo, hi):
    """Take the lowest and highest flux-ratio intervals as free coordinates."""
    mid = intersect(Q / (lo * hi), Box(lo.lo, hi.hi))
    if mid is None:
        return "order"
    q = (lo, mid, hi)
    C, s, a, B = edge(q)
    if sum(s).lo > 14:
        return "occupation"
    p = [UNIT] * 3
    for _ in range(5):
        u = contract(C, s, a, B, p)
        if u is None:
            return "mass"
        if p == u:
            break
        p = u
    L = local(p, C, B)[2]
    dp, dq, dl = gradients(q, p, L)
    if gap(dp) > TOL:
        return "probability gradient"
    if gap(dq) > TOL:
        return "flux gradient"

    # Join the center to a candidate linearly in p,L and log q. Both
    # constraints are retained, and all coordinates stay in their intervals.
    qm = (lo.middle(), Q / (lo.middle() * hi.middle()), hi.middle())
    pm = (1 - p[1].middle() - p[2].middle(), p[1].middle(), p[2].middle())
    if not mid.lo <= qm[1] <= mid.hi or not p[0].lo <= pm[0] <= p[0].hi:
        return None
    ell = L.middle()
    err = TOL + maxabs(L - ell) * maxabs(dl)
    for i in (0, 2):
        err += maxabs(dq[i] - dq[1]) * maxabs(q[i] - qm[i]) / q[i].lo
    for i in (1, 2):
        err += maxabs(dp[i] - dp[0]) * maxabs(p[i] - pm[i])
    if abs(objective(qm, pm, ell) - 3) > err:
        return "value"
    return None


def split(x):
    return (Box(x.lo, x.middle()), Box(x.middle(), x.hi))


def certify():
    stack = [(Box(R(".15"), R(".481")), Box(R(".48"), R(".84")), 0)]
    counts = Counter()
    depth = 0
    while stack:
        left, right, d = stack.pop()
        result = test(left, right)
        if result is not None:
            counts[result] += 1
            depth = max(depth, d)
            continue
        check(d < 32, "unresolved stationarity box")
        if left.hi - left.lo > right.hi - right.lo:
            stack.extend((u, right, d + 1) for u in split(left))
        else:
            stack.extend((left, u, d + 1) for u in split(right))
    check(
        counts == Counter({"order": 77, "occupation": 10, "flux gradient": 1020, "value": 113})
        and depth == 18,
        "stationarity subdivision",
    )
    print(
        "Stationarity excluded on", sum(counts.values()), "rectangles, depth", depth, dict(counts)
    )
    return counts, depth


def identities():
    """Symbolic independent checks of the objective and gradients."""
    import sympy as sp

    q0, q1, q2 = sp.symbols("q0 q1 q2", positive=True)
    h, x = sp.symbols("h x", positive=True)
    z = 2 * x - h * x / (x + 2 * h)
    check(
        sp.cancel(
            x**3 / (x + 2 * h)
            - (z - h) ** 2 / 4
            - h * h
            + h**3 * (5 * h + 2 * x) / (2 * h + x) ** 2
        )
        == 0,
        "dual approximation",
    )
    check(sp.cancel(x**2 / (x + h) - (z - h) / 2 - h**3 / ((x + h) * (x + 2 * h))) == 0, "slope")
    q = [q0, q1, q2]
    u = prod(q)
    a = prod(1 - j for j in q) / (1 - u)
    C = [(1 - j) * (1 - u / j) / (1 - u) for j in q]
    check(sp.cancel(sum(C) ** 2 - 2 * sum(v * v for v in C) - 4 * a + a * a) == 0, "three arcs")
    s = [(1 + r) / (1 - r) for r in q]
    for i, j, k in CYCLIC:
        check(sp.cancel(C[i] - a * (s[j] + s[k]) / 2) == 0, "opposite arc")
    # Differentiate the constrained scalar directly. Here Q stays constant.
    q[1] = Q / (q0 * q2)
    p1, p2, L = sp.symbols("p1 p2 L")
    p = [1 - p1 - p2, p1, p2]
    C, s, a, B = edge(q)
    y = [C[k] * p[j] + C[j] * p[k] for i, j, k in CYCLIC]
    P2 = sum(C[i] * p[j] * p[k] for i, j, k in CYCLIC)
    direct = (
        4 * (L + H) * (R(7, 8) + P2)
        + 4 * a * prod(p)
        - sum((p[i] - H * B[i]) * ((L + y[i]) ** 2 + 4 * H**2) for i in range(3))
    )
    dp, dq, dl = gradients(q, p, L)
    grads = [direct.diff(u) for u in (p1, p2, L)] + [r * direct.diff(r) for r in (q0, q2)]
    raw = dp[1] - dp[0], dp[2] - dp[0], dl, dq[0] - dq[1], dq[2] - dq[1]
    for u, v in zip(grads, raw, strict=True):
        check(sp.cancel(sp.together(u - v)) == 0, "projected gradient")


if __name__ == "__main__":
    identities()
    certify()
